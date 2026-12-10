"""Tests the rules require before the counted per-side run (STOP on failure)."""
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_perside as rp  # noqa: E402

fm, study = rp.fm, rp.study


def test_1_dt0_reproduces_symmetric_functions():
    th15 = np.array([-0.3626, 1.905, -0.1464, -0.0606, -0.3417, 1.0125, -0.02, 3.0428, -0.4317, -0.7759, -1.3712, 0.0192, -9.9768, 1.6027, 6.3969])
    th = np.concatenate([th15, [0.0]])
    for side in (+1.0, -1.0):
        for z in (study.SLOW[0], study.FAST[0]):
            d = np.array([0.0, 30.0, 90.0, 150.0, 179.0])
            a = np.array([rp.profile_side(th, dd, z, z, side)[0] for dd in d])
            b = np.array([fm.profile(th15, dd, z)[0] for dd in d])
            assert np.abs(a - b).max() <= 1e-12
            for q in study.QS:
                ea, ca = rp.extent_side(th, z, q, side)
                eb, cb = fm.extent(th15, z, q)
                assert abs(ea[0] - eb[0]) <= 1e-12 and ca[0] == cb[0]
        pa = rp.reach_parts_side(th, study.THRESHOLD, study.SLOW, study.FAST, side)
        pb = fm.reach_parts(th15, study.THRESHOLD, study.SLOW, study.FAST)
        for name in pa:
            assert abs(pa[name]["deg"][0] - pb[name]["deg"][0]) <= 1e-12
    bs = rp.between_sides(th, None, study.THRESHOLD)
    assert all(abs(v["value"]) <= 1e-12 for v in bs["reach_plus_minus_minus"].values() if v["value"] is not None)


def test_2_stored_symmetric_quantities_reproduce():
    stored = json.loads(rp.STORED.read_text())["model_T"]
    th = np.concatenate([np.asarray(stored["theta_fit"], float), [0.0]])
    for side in (+1.0, -1.0):
        q = rp.quantities_side(th, None, study.THRESHOLD, side)
        for name in ("slow", "full", "level_only", "core_only_change", "floor_only"):
            assert abs(q["reach"][name]["deg"] - stored["reach"][name]["deg"]) <= 1e-6, name
        for key in stored["extent"]:
            for third in ("slow", "fast"):
                assert abs(q["extent"][key][third]["deg"] - stored["extent"][key][third]["deg"]) <= 1e-6, (key, third)


def test_3_shift_invariance_of_the_reach():
    th = np.array([-0.3841, 1.9375, -0.1989, -0.0607, -0.5095, 1.0328, -0.219, 3.0318, -0.3675, -0.6514, -1.3441, 0.0768, -7.2195, 0.6633, 4.5221, 1.4026])
    th2 = th.copy(); th2[0] += 0.5
    for side in (+1.0, -1.0):
        a = rp.reach_side(th, study.THRESHOLD, study.FAST[0], study.FAST[1], study.FAST[0], study.FAST[0], side)[0][0]
        b = rp.reach_side(th2, study.THRESHOLD + 0.5, study.FAST[0], study.FAST[1], study.FAST[0], study.FAST[0], side)[0][0]
        assert abs(a - b) <= 1e-9


def test_4_asymmetric_theta_larger_extent_on_the_stronger_side():
    th = np.array([-0.3841, 1.9375, -0.1989, -0.0607, -0.5095, 1.0328, -0.219, 3.0318, -0.3675, -0.6514, -1.3441, 0.0768, -5.0, 0.0, math.log(90.0), 1.2])
    ep, _ = rp.extent_side(th, study.FAST[0], 1e-3, +1.0)
    em, _ = rp.extent_side(th, study.FAST[0], 1e-3, -1.0)
    assert ep[0] > em[0]
    assert rp.far_share_at(th, ep, study.FAST[0], +1.0)[0] > rp.far_share_at(th, em, study.FAST[0], -1.0)[0] - 1e-9


def test_5_censoring_flag_when_the_far_amplitude_exceeds_q_at_180():
    th = np.array([-0.3841, 1.9375, -0.1989, -0.0607, -0.5095, 1.0328, -0.219, 3.0318, -0.3675, -0.6514, -1.3441, 0.0768, -2.0, 0.0, math.log(600.0), 0.0])
    e, c = rp.extent_side(th, study.FAST[0], 1e-3, +1.0)
    assert bool(c[0]) and e[0] >= 180.0 - 1e-9
    e2, c2 = rp.extent_side(th, study.FAST[0], 0.5, +1.0)
    assert not bool(c2[0])


def run_all():
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
