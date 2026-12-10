"""Tests the rules require before any counted run that uses simulate_x (STOP on failure)."""
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import simulate_x as sx  # noqa: E402
tm, rm = sx.tm, sx.rm

THETA_T = np.array([-0.3626, 1.905, -0.1464, -0.0606, -0.3417, 1.0125, -0.02, 3.0428, -0.4317, -0.7759, -1.3712, 0.0192,
                    -9.9768, 1.6027, 6.3969])
THETA_EW = np.array([-0.3841, 1.9375, -0.1989, -0.0607, -0.5095, 1.0328, -0.219, 3.0318, -0.3675, -0.6514, -1.3441, 0.0768,
                     -7.2195, 0.6633, 4.5221, 1.4026])
THETA_G = np.array([0.204603, 1.728868, -0.622381, 0.00512, -0.332354, 0.99495, -0.616145, 3.104945, -0.362575, -0.632203,
                    -1.476016, 0.4, 0.243223])


def _toy(seed=3, n_ev=60, per=3):
    rng = np.random.default_rng(seed)
    event = np.repeat(np.arange(n_ev), per)
    part = {"event": event, "n_events": n_ev, "z": rng.standard_normal(n_ev),
            "speed": np.repeat(rng.uniform(400, 1800, n_ev), per), "craft": rng.integers(0, 3, event.size),
            "L": rng.uniform(-180, 180, event.size), "shift": rng.uniform(30, 80, event.size)}
    return part, np.full(event.size, -2.3)


def test_1_model_T_at_p2_dt0():
    part, limit = _toy()
    th, lp, dt = sx.theta_from_T(THETA_T)
    y1, d1, k1 = sx.simulate(part, limit, th, lp, dt, np.random.default_rng([11, 1]))
    Y, D, K = tm.simulate(part, limit, THETA_T, np.random.default_rng([11, 1]), 1, variant="T")
    assert (d1 == D[0]).all() and (k1 == K[0]).all()
    assert np.abs(y1 - Y[0])[d1].max() <= 1e-6, np.abs(y1 - Y[0])[d1].max()


def test_2_model_G_far_off_any_p():
    part, limit = _toy(seed=5)
    for lp in (math.log(1.275353), math.log(2.0)):
        th, _, dt = sx.theta_from_G(np.concatenate([THETA_G[:12], [lp]]))
        y1, d1, k1 = sx.simulate(part, limit, th, lp, dt, np.random.default_rng([12, 1]))
        y2, d2, k2 = rm.simulate_g(part, limit, np.concatenate([THETA_G[:12], [lp]]), np.random.default_rng([12, 1]))
        assert (d1 == d2).all() and (k1 == k2).all()
        assert np.abs(y1 - y2).max() <= 1e-12, np.abs(y1 - y2).max()


def test_3_variant_V2_at_p2_far_off():
    part, limit = _toy(seed=6)
    th = THETA_T.copy(); th[12] = -np.inf
    y1, d1, k1 = sx.simulate(part, limit, th, math.log(2.0), 0.0, np.random.default_rng([13, 1]))
    Y, D, K = tm.simulate(part, limit, THETA_T, np.random.default_rng([13, 1]), 1, variant="V2")
    assert (d1 == D[0]).all() and (k1 == K[0]).all()
    assert np.abs(y1 - Y[0])[d1].max() <= 1e-6


def test_4_dt_changes_only_the_far_side_amplitude():
    part, limit = _toy(seed=7)
    th, lp, _ = sx.theta_from_EW(THETA_EW)
    th0 = th.copy(); th0[12] = -3.0; th0[14] = math.log(90.0)     # a strong far component so the side term is visible
    y0, _, _ = sx.simulate(part, limit, th0, lp, 0.0, np.random.default_rng([14, 1]))
    yp, _, _ = sx.simulate(part, limit, th0, lp, 1.4, np.random.default_rng([14, 1]))
    assert not np.allclose(y0, yp)
    # with the far component off, dt has no effect at all
    th_off = th0.copy(); th_off[12] = -np.inf
    a, _, _ = sx.simulate(part, limit, th_off, lp, 0.0, np.random.default_rng([15, 1]))
    b, _, _ = sx.simulate(part, limit, th_off, lp, 1.4, np.random.default_rng([15, 1]))
    assert np.array_equal(a, b)


def test_5_mapping_helpers():
    th, lp, dt = sx.theta_from_EW(THETA_EW)
    assert th.size == 15 and abs(dt - 1.4026) < 1e-12 and abs(lp - math.log(2.0)) < 1e-12
    th, lp, dt = sx.theta_from_G(THETA_G)
    assert th.size == 15 and th[12] == -np.inf and abs(lp - 0.243223) < 1e-12 and dt == 0.0


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
