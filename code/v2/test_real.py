"""Checks on the real-data code.  None of them reads a real intensity."""

import csv
import hashlib
import json
import math
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pytest
import torch

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import gate  # noqa: E402
import model  # noqa: E402
import real_data  # noqa: E402
import sim_checks  # noqa: E402

LIMIT = sim_checks.LIMIT
GRID = gate.start_grid()


def _theta(**changes):
    theta = model.START.copy()
    theta[0], theta[3], theta[5], theta[6], theta[7], theta[10], theta[11] = -3.0, 0.1, math.log(1.2), math.log(0.7), \
        math.log(20.0), math.log(0.3), 0.2
    for name, value in changes.items():
        theta[model.NAMES.index(name)] = value
    return torch.tensor(theta)


def _pair(pattern, values=(0.4, -0.3)):
    number = lambda v: torch.tensor(v, dtype=torch.float64)  # noqa: E731
    return {"speed": number([1100.0, 1100.0]), "L": number([20.0, -70.0]), "shift": number([55.0, 50.0]),
            "z": number([0.4]), "event": torch.tensor([0, 0]), "craft": torch.tensor([0, 1]), "n_events": 1,
            "y": number([v if d else 0.0 for v, d in zip(values, pattern)]), "detected": torch.tensor(list(pattern)),
            "limit": number([-0.6, -0.9])}


def _synthetic(name="N8", replicate=0, seed=6000):
    geo, rows = gate.geometry(), real_data.analysis_rows()
    sample, y, detected = gate.simulate(geo, np.random.default_rng([seed, list(gate.SCENARIOS).index(name), replicate]),
                                        LIMIT, **gate.SCENARIOS[name])
    keep = sim_checks.kept_rows(geo, sample)
    return sample, y, detected, rows["year"][keep], real_data.location_doubt(rows["event"])[keep]


def _good(**changes):
    return {"s1": 0.1, "declared": True, "at_bound": [], "harmless_bounds": ["outlier_share (high)"],
            "converged": True, "error": None, **changes}


# ---------------------------------------------------------------- reading

@pytest.mark.parametrize("text,expected", [("...", ("no", None, "not detected")), ("…", ("no", None, "not detected")),
                                           ("0.25", ("yes", 0.25, "value")), (" 12 ", ("yes", 12.0, "value")),
                                           ("> 3", ("yes", 3.0, "lower limit")), (">3.5", ("yes", 3.5, "lower limit")),
                                           ("0", ("unknown", None, "non-positive")),
                                           ("0.0", ("unknown", None, "non-positive")),
                                           ("> 0", ("unknown", None, "non-positive")),
                                           ("BG", ("unknown", None, "other")), ("DG", ("unknown", None, "other")),
                                           ("", ("unknown", None, "other")), ("1.2(ESP)", ("unknown", None, "other"))])
def test_cells_follow_the_catalog_notes(text, expected):
    assert real_data.parse_cell(text, True) == expected


def test_values_are_dropped_unless_asked_for():
    assert real_data.parse_cell("0.25", False) == ("yes", None, "value")
    assert real_data.parse_cell("> 3", False) == ("yes", None, "lower limit")


def test_values_cannot_be_read_without_the_lock(tmp_path, monkeypatch):
    monkeypatch.setattr(real_data, "LOCK", tmp_path / "missing.sha256")
    monkeypatch.setattr(urllib.request, "urlopen", lambda *a, **k: pytest.fail("downloaded before the lock check"))
    with pytest.raises(SystemExit, match="stay closed"):
        real_data.read_catalog(keep_values=True)


def test_a_changed_or_incomplete_lock_is_refused(tmp_path, monkeypatch):
    lock = tmp_path / "lock.sha256"
    monkeypatch.setattr(real_data, "LOCK", lock)
    lock.write_text("".join(f"{'0' * 64}  {name}\n" for name in real_data.LOCKED))
    with pytest.raises(SystemExit, match="changed after it was locked|is missing"):
        real_data.require_lock()
    lock.write_text(f"{'0' * 64}  real_data.py\n")
    with pytest.raises(SystemExit, match="not locked"):
        real_data.require_lock()


def test_frozen_files_are_checked_against_code_sha256(tmp_path):
    (tmp_path / "a.py").write_text("one")
    good = hashlib.sha256(b"one").hexdigest()
    (tmp_path / "code.sha256").write_text(f"{good}  a.py\n")
    real_data.verify_frozen(tmp_path)
    (tmp_path / "a.py").write_text("two")
    with pytest.raises(SystemExit, match="not the confirmed version"):
        real_data.verify_frozen(tmp_path)
    real_data.verify_frozen()  # the real frozen files are the confirmed ones


def test_lock_covers_rules_code_and_inputs():
    for name in ("REAL_DATA_RULES.md", "real_data.py", "test_real.py", "sim_checks.py", "model.py", "gate.py",
                 "code.sha256", "../../rows.npz"):
        assert name in real_data.LOCKED


def test_location_doubt_matches_the_inventory_flags():
    rows = real_data.analysis_rows()
    saved = list(csv.DictReader((real_data.INVENTORY / "data/richardson_2009_2023.csv").open()))
    flagged = {f"R{i:04d}" for i, r in enumerate(saved) if r["STB_flag"] or r["L1_flag"] or r["STA_flag"]}
    doubt = real_data.location_doubt(rows["event"])
    assert set(rows["event"][doubt]) == flagged & set(rows["event"])
    assert 0 < doubt.sum() < doubt.size


def test_unit_puts_the_documented_threshold_near_the_tested_limit():
    """The catalog's threshold, about 1e-4, must land near the limit of the synthetic test, so that the
    level parameter a0 stays well inside its bounds (in catalog units it would need about -7.6)."""
    assert abs(math.log(1e-4 / real_data.UNIT) - LIMIT) < 1.0
    assert all(abs(math.log(1e-4 / real_data.UNIT) + s - LIMIT) < 2.0 for s in real_data.STARTS)


# ---------------------------------------------------------------- rows and limits

def test_subset_drops_eruptions_without_detection_and_keeps_the_scaling():
    geo = gate.geometry()
    detected = np.ones(geo["event"].size, bool)
    lonely = geo["event"] == 5
    detected[lonely] = False
    part, y, flags, keep = real_data.subset(geo, np.arange(detected.size, dtype=float), detected, np.ones(detected.size, bool))
    assert not keep[lonely].any() and keep[~lonely].all()
    assert part["n_events"] == geo["n_events"] - 1
    assert np.array_equal(np.unique(part["event"]), np.arange(part["n_events"]))
    assert np.array_equal(part["z"], np.delete(geo["z"], 5))


def test_limits_by_spacecraft_and_period():
    craft = np.array([0, 0, 0, 1, 1, 1])
    group = np.array([0, 0, 1, 0, 1, 1])
    y = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    detected = np.array([True, True, True, True, False, True])
    limits = real_data.group_limits(y, detected, craft, group)
    assert np.allclose(limits + 1e-9, [1.0, 1.0, 3.0, 4.0, 6.0, 6.0])


def test_weakest_five_percent_become_non_detections_and_ties_cannot_empty_the_check():
    craft = np.zeros(40, int)
    out, changed = real_data.raise_limits(np.arange(1.0, 41.0), np.ones(40, bool), craft)
    assert out.sum() == 38 and not out[:2].any() and changed == {0: 2}
    tied = np.concatenate([[1.0, 1.0, 1.0], np.arange(2.0, 39.0)])
    out, changed = real_data.raise_limits(tied, np.ones(40, bool), craft)
    assert changed == {0: 3} and not out[:3].any() and out[3:].all()
    small, changed = real_data.raise_limits(np.arange(1.0, 20.0), np.ones(19, bool), np.zeros(19, int))
    assert small.all() and changed == {0: 0}  # fewer than 20 detections: floor(5%) is 0


def test_every_analysis_is_built_with_the_right_rows():
    sample, y, detected, years, doubt = _synthetic()
    plan = real_data.analyses(sample, y, detected, years, doubt)
    assert list(plan)[:4] == ["primary", "R1", "R2", "R3"]
    assert set(np.unique(plan["R4 without L1"]["geo"]["craft"])) <= {0, 1}
    assert 2 not in plan["R4 without STEREO-B"]["geo"]["craft"]
    assert plan["R5 2009-2017"]["geo"]["n_events"] + plan["R5 2018-2023"]["geo"]["n_events"] == plan["primary"]["geo"]["n_events"]
    assert plan["R3"]["geo"]["n_events"] < plan["primary"]["geo"]["n_events"]
    changed = plan["R2"]["note"]["changed_per_spacecraft"]
    assert all(n >= math.floor(0.05 * (detected & (sample["craft"] == c)).sum()) for c, n in changed.items())
    assert plan["R2"]["detected"].sum() == detected.sum() - sum(changed.values())  # dropped eruptions had none left
    assert plan["detection only"]["detection_only"] and not plan["primary"]["detection_only"]
    for inputs in plan.values():  # every eruption keeps at least one detection
        hit = np.zeros(inputs["geo"]["n_events"], bool)
        np.logical_or.at(hit, inputs["geo"]["event"], inputs["detected"])
        assert hit.all()
    check_mode = real_data.analyses(sample, np.zeros(y.size), detected, years, doubt, with_r2=False)
    assert "R2" not in check_mode and "primary" in check_mode


@pytest.mark.parametrize("option", sorted(real_data.COUNTING))
def test_every_counted_check_is_an_analysis(option):
    sample, y, detected, years, doubt = _synthetic()
    plan = real_data.analyses(sample, y, detected, years, doubt)
    assert set(real_data.COUNTING[option]) <= set(plan)
    assert real_data.COUNTED in real_data.COUNTING.values()
    results = {name: _good() for name in plan}
    assert real_data.verdict(results, real_data.COUNTING[option]).startswith("declared and holds, positive")


def test_simulate_accepts_per_row_limits():
    geo = gate.geometry()
    a = gate.simulate(geo, np.random.default_rng(11), LIMIT, **gate.SCENARIOS["N8"])
    b = gate.simulate(geo, np.random.default_rng(11), np.full(geo["event"].size, LIMIT), **gate.SCENARIOS["N8"])
    assert all(np.array_equal(a[0][k], b[0][k]) for k in ("L", "speed", "z", "event"))
    assert np.array_equal(a[1], b[1]) and np.array_equal(a[2], b[2])


@pytest.mark.parametrize("replicate", [0, 1, 2])
def test_kept_rows_are_recovered(replicate):
    geo = gate.geometry()
    sample, _, _ = gate.simulate(geo, np.random.default_rng([6000, 8, replicate]), LIMIT, **gate.SCENARIOS["N8"])
    keep = sim_checks.kept_rows(geo, sample)
    assert keep.sum() == sample["L"].size
    assert np.unique(geo["event"][keep]).size == sample["n_events"]


# ---------------------------------------------------------------- likelihood pieces

def test_detection_only_patterns_add_up_to_one():
    theta = _theta()
    with real_data.only_detections():
        total = sum(float(torch.exp(model.event_log_likelihood(theta, _pair(p), GRID)[0]))
                    for p in ((True, True), (True, False), (False, True)))
    assert total == pytest.approx(1.0, abs=1e-9)


def test_detection_only_ignores_the_values_and_restores_the_model():
    theta, original = _theta(), model.noise_terms
    with real_data.only_detections():
        a = model.event_log_likelihood(theta, _pair((True, False), (0.4, 0.0)), GRID)
        b = model.event_log_likelihood(theta, _pair((True, False), (3.0, 0.0)), GRID)
    assert torch.allclose(a, b, atol=1e-12)
    assert model.noise_terms is original
    full_a = model.event_log_likelihood(theta, _pair((True, False), (0.4, 0.0)), GRID)
    full_b = model.event_log_likelihood(theta, _pair((True, False), (3.0, 0.0)), GRID)
    assert not torch.allclose(full_a, full_b)


def test_predicted_shares_match_pattern_probabilities():
    theta = _theta()
    with real_data.only_detections():
        p = {pattern: float(torch.exp(model.event_log_likelihood(theta, _pair(pattern), GRID)[0]))
             for pattern in ((True, True), (True, False), (False, True))}
    shares = real_data.detection_shares(theta, _pair((True, True)), GRID)
    assert shares[0] == pytest.approx(p[True, True] + p[True, False], abs=1e-9)
    assert shares[1] == pytest.approx(p[True, True] + p[False, True], abs=1e-9)


# ---------------------------------------------------------------- bounds, starts and verdict

def test_only_the_listed_bounds_are_harmless():
    names = dict(zip(model.NAMES, model.BOUNDS))
    theta = model.START.copy()
    theta[model.NAMES.index("outlier_share")] = names["outlier_share"][1]
    theta[model.NAMES.index("log_width_sd")] = names["log_width_sd"][0]
    assert real_data.bounds_reached(theta) == ([], ["log_width_sd (low)", "outlier_share (high)"])
    theta[model.NAMES.index("a0")] = names["a0"][0]
    theta[model.NAMES.index("log_centre_sd")] = names["log_centre_sd"][1]
    problem, _ = real_data.bounds_reached(theta)
    assert problem == ["a0 (low)", "log_centre_sd (high)"]


def test_a_non_finite_loss_is_never_kept(monkeypatch):
    losses = iter([math.nan, 2.0, 1.0, math.inf, 3.0])

    def fake(inputs, shift):
        return {"theta": np.full(12, shift), "se": np.full(12, 0.01), "loss": next(losses), "converged": True,
                "at_bound": [], "harmless_bounds": [], "shift": shift}

    monkeypatch.setattr(real_data, "fit_one", fake)
    inputs = {"geo": {"n_events": 1}, "y": np.zeros(2), "detected": np.ones(2, bool)}
    best = real_data.fit_best(inputs)
    assert best["loss"] == 1.0 and best["chosen_shift"] == 0.0 and best["converged"]


def test_verdict_follows_the_outcome_table():
    results = {"primary": _good(), **{k: _good() for k in real_data.COUNTED}}
    assert real_data.verdict(results).startswith("declared and holds, positive")
    assert real_data.verdict({**results, "R2": _good(declared=False)}).startswith("declared, but a counted check disagrees")
    assert real_data.verdict({**results, "R2": _good(s1=-0.1)}).startswith("declared, but a counted check disagrees")
    assert real_data.verdict({**results, "R1": _good(converged=False)}).startswith(
        "declared, but a counted check is not interpretable")
    assert real_data.verdict({**results, "R3": _good(at_bound=["a0 (low)"])}).startswith(
        "declared, but a counted check is not interpretable")
    assert real_data.verdict({**results, "R3": _good(error="boom")}).startswith(
        "declared, but a counted check is not interpretable")
    negative = {k: _good(s1=-0.1) for k in results}
    assert real_data.verdict(negative).startswith("declared and holds, negative")
    assert real_data.verdict({**results, "primary": _good(declared=False)}).startswith("not declared")
    assert real_data.verdict({**results, "primary": _good(at_bound=["a0 (low)"])}).startswith("not interpretable")
    assert real_data.verdict({**results, "primary": _good(converged=False)}).startswith("not interpretable")


def test_width_ratio_is_one_without_a_slope():
    geo = gate.geometry()
    flat = real_data.width_ratio({"s1": 0.0, "low": -0.1, "high": 0.1}, geo)
    assert flat["ratio"] == 1.0 and flat["low"] < 1.0 < flat["high"] and flat["z_gap"] > 1.5


# ---------------------------------------------------------------- the one-shot run

def _isolated_run(tmp_path, monkeypatch, lock_text="lock one"):
    lock = tmp_path / "lock.sha256"
    lock.write_text(lock_text)
    for name, path in (("LOCK", lock), ("ATTEMPTS", tmp_path / "attempts.log"), ("PARTIAL", tmp_path / "partial.jsonl"),
                       ("RESULT", tmp_path / "result.json")):
        monkeypatch.setattr(real_data, name, path)
    monkeypatch.setattr(real_data, "require_lock", lambda: None)
    monkeypatch.setattr(real_data, "DEVICE", torch.device("cpu"))


def test_an_attempt_is_recorded_before_the_values_are_read(tmp_path, monkeypatch):
    _isolated_run(tmp_path, monkeypatch)
    seen = {}

    def crash(keep_values=False):
        seen["attempts"] = [json.loads(line) for line in real_data.ATTEMPTS.read_text().splitlines()]
        raise RuntimeError("simulated crash after the values were opened")

    monkeypatch.setattr(real_data, "read_catalog", crash)
    with pytest.raises(RuntimeError):
        real_data.run()
    assert len(seen["attempts"]) == 1 and seen["attempts"][0]["event"].startswith("start")
    (tmp_path / "lock.sha256").write_text("lock two")  # a changed lock after an attempt
    with pytest.raises(SystemExit, match="different lock"):
        real_data.run()


def test_a_finished_run_cannot_be_repeated(tmp_path, monkeypatch):
    _isolated_run(tmp_path, monkeypatch)
    real_data.RESULT.write_text("{}")
    monkeypatch.setattr(real_data, "read_catalog", lambda keep_values=False: pytest.fail("values read twice"))
    with pytest.raises(SystemExit, match="already been run"):
        real_data.run()


# ---------------------------------------------------------------- the fitted path

def test_primary_path_is_the_frozen_fit(monkeypatch):
    monkeypatch.setattr(gate, "DEVICE", real_data.DEVICE)
    frozen = gate.one(("N8", 0, LIMIT, 6000))
    sample, y, detected, years, doubt = _synthetic()
    mine = real_data.fit_one(real_data.analyses(sample, y, detected, years, doubt)["primary"], 0.0)
    assert mine["theta"][3] == pytest.approx(frozen["s1"], abs=1e-4)
    assert mine["se"][3] == pytest.approx(frozen["se"], abs=1e-4)


def test_best_of_several_starts_and_fit_check():
    sample, y, detected, years, doubt = _synthetic("P1", 0)
    inputs = real_data.analyses(sample, y, detected, years, doubt)["primary"]
    best = real_data.fit_best(inputs, (0.0, 1.0))
    assert best["loss"] == min(s["loss"] for s in best["starts"])
    assert best["s1"] == pytest.approx(0.2, abs=0.07) and best["declared"] and real_data.interpretable(best)
    table = real_data.fit_check(np.array(best["theta"]), inputs)
    assert len(table) == 7 and all(0.0 <= t["predicted"] <= 1.0 for t in table if t["rows"])
    assert sum(t["rows"] for t in table[:3]) == inputs["y"].size
