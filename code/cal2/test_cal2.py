"""Unit tests the rules require before any counted run: the generator reproduces the frozen generators in the
limits p = 2 (model T) and t0 = -inf with the model-G exponent (model G), draw for draw at the same seed."""
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cal2_model as cm2  # noqa: E402
tm, rm, v2 = cm2.tm, cm2.rm, cm2.v2


def _toy(seed=3, n_ev=40, per=3):
    rng = np.random.default_rng(seed)
    event = np.repeat(np.arange(n_ev), per)
    part = {"event": event, "n_events": n_ev, "z": rng.standard_normal(n_ev),
            "speed": np.repeat(rng.uniform(400, 1800, n_ev), per), "craft": rng.integers(0, 3, event.size),
            "L": rng.uniform(-180, 180, event.size), "shift": rng.uniform(30, 80, event.size)}
    limit = np.full(event.size, -2.3)
    return part, limit


THETA_T = np.array([-0.3626, 1.905, -0.1464, -0.0606, -0.3417, 1.0125, -0.02, 3.0428, -0.4317, -0.7759, -1.3712, 0.0192,
                    -9.9768, 1.6027, 6.3969])


def test_matches_model_T_when_p_is_2():
    part, limit = _toy()
    y1, d1, k1 = cm2.simulate_gt(part, limit, THETA_T, math.log(2.0), np.random.default_rng([11, 1]))
    Y, D, K = tm.simulate(part, limit, THETA_T, np.random.default_rng([11, 1]), 1, variant="T")
    assert (d1 == D[0]).all() and (k1 == K[0]).all()
    assert np.allclose(y1, Y[0], atol=1e-6), np.abs(y1 - Y[0]).max()   # EPS = 1e-6 deg^2 inside the core only


def test_matches_model_G_when_far_is_off():
    part, limit = _toy(seed=5)
    log_p = math.log(1.2753)
    theta = THETA_T.copy()
    theta[12] = -np.inf                                         # far component off
    y1, d1, k1 = cm2.simulate_gt(part, limit, theta, log_p, np.random.default_rng([12, 1]))
    theta_g = np.concatenate([THETA_T[:12], [log_p]])
    y2, d2, k2 = rm.simulate_g(part, limit, theta_g, np.random.default_rng([12, 1]))
    assert (d1 == d2).all() and (k1 == k2).all()
    assert np.allclose(y1, y2, atol=1e-12), np.abs(y1 - y2).max()


def test_cusp_and_far_change_the_profile():
    part, limit = _toy(seed=7)
    yT, _, _ = cm2.simulate_gt(part, limit, THETA_T, math.log(2.0), np.random.default_rng([13, 1]))
    yG, _, _ = cm2.simulate_gt(part, limit, THETA_T, math.log(1.2753), np.random.default_rng([13, 1]))
    assert not np.allclose(yT, yG)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
