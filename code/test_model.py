"""Checks of the base law and the likelihood."""

import sys
from pathlib import Path

import numpy as np
import pytest
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gate import fit, simulate, tensors  # noqa: E402
from model import OFFSET, SLOPE, WIDTH, footpoint_shift, negative_log_likelihood  # noqa: E402


def test_published_values_at_25_mev():
    assert WIDTH == pytest.approx(38.8, abs=0.1)
    assert OFFSET == pytest.approx(17.35, abs=0.1)
    assert SLOPE == pytest.approx(2.77e-3, abs=2e-5)
    assert float(footpoint_shift(1.0, 400.0)) == pytest.approx(59.5, abs=1.5)


def _geo(events=1500, seed=0):
    rng = np.random.default_rng(seed)
    event = np.repeat(np.arange(events), 3)
    speed_event = np.exp(rng.normal(np.log(700), 0.45, events))
    z = (np.log(speed_event) - np.log(speed_event).mean()) / np.log(speed_event).std()
    return {"event": event, "n_events": events, "speed": speed_event[event], "z": z,
            "L": rng.uniform(-120, 120, event.size), "shift": rng.uniform(45, 75, event.size)}


def test_large_sample_recovers_width_and_strength_slopes():
    torch.set_num_threads(2)
    geo = _geo()
    geo, y, detected = simulate(geo, np.random.default_rng(3), -2.0, a1=0.4, s1=0.2)
    result = fit(geo, tensors(geo, y, detected, -2.0), use_values=True, free_width_slope=True)
    assert result.x[1] == pytest.approx(0.4, abs=0.12)
    assert result.x[6] == pytest.approx(0.2, abs=0.06)


def test_likelihood_of_certain_single_observer_selection_is_normalized():
    # One observer per eruption and selection on detection: a detection-only
    # likelihood must then equal probability one for every eruption.
    geo = {"event": np.arange(5), "n_events": 5, "speed": np.full(5, 600.0), "z": np.zeros(5),
           "L": np.linspace(-90, 90, 5), "shift": np.full(5, 60.0)}
    data = tensors(geo, np.ones(5), np.ones(5, bool), 0.0)
    zero = torch.zeros(5, dtype=torch.float64)
    value = negative_log_likelihood(data, zero, zero, 0.0, torch.tensor(1.0, dtype=torch.float64),
                                    torch.tensor(0.7, dtype=torch.float64), use_values=False)
    assert float(value) == pytest.approx(0.0, abs=1e-8)
