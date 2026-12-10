"""Checks that the version-2 likelihood and errors can be trusted."""

import sys
from pathlib import Path

import numpy as np
import pytest
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gate import SCENARIOS, geometry, integration_grid, simulate, start_grid, store_path, tensors  # noqa: E402
from model import START, even_grid, event_log_likelihood, fit, fit_two_stage, noise_terms, on_device  # noqa: E402

DEVICE = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")


def _total_width_score(data, grid, theta, chunk=60, step=1e-4):
    """d(total log likelihood)/d(s1), a few eruptions at a time so that very fine grids fit in memory."""
    total = 0.0
    for start in range(0, data["n_events"], chunk):
        stop = min(start + chunk, data["n_events"])
        keep = (data["event"] >= start) & (data["event"] < stop)
        part = {k: data[k][keep] for k in ("speed", "L", "shift", "craft", "y", "detected", "limit")}
        part.update(event=data["event"][keep] - start, z=data["z"][start:stop], n_events=stop - start)
        moved, nodes = on_device(part, grid, DEVICE)
        point = torch.tensor(theta, device=DEVICE)
        shift = torch.zeros_like(point)
        shift[3] = step
        with torch.no_grad():
            difference = event_log_likelihood(point + shift, moved, nodes) - event_log_likelihood(point - shift, moved, nodes)
        total += float(difference.sum()) / (2 * step)
    return total


@pytest.mark.parametrize("replicate,centre_sd,tau_within,width_sd", [(37, 20.0, 0.55, 0.35), (37, 1.0, 0.69, 0.25), (1, 20.0, 0.55, 0.35)])
def test_grid_does_not_move_the_width_slope(replicate, centre_sd, tau_within, width_sd):
    """A grid error g in the width score moves the fitted slope by about g * se^2.  Require under a tenth of se = 0.018."""
    torch.set_num_threads(5)
    rng = np.random.default_rng([2000, list(SCENARIOS).index("N8"), replicate])
    sample, y, detected = simulate(geometry(), rng, -1.6, redraws=800, **SCENARIOS["N8"])
    data = tensors(sample, y, detected)
    theta = START.copy()
    theta[5], theta[6] = np.log(1.3 if tau_within < 0.6 else 1.15), np.log(tau_within)
    theta[7], theta[10] = np.log(centre_sd), np.log(width_sd)
    reference = _total_width_score(data, even_grid(31, 91, 75, span=5.5, radius=5.5), theta)
    used = _total_width_score(data, integration_grid(), theta)
    assert abs(used - reference) * 0.018 ** 2 < 0.0018


def _sample(seed, **truth):
    geo = geometry()
    sample, y, detected = simulate(geo, np.random.default_rng(seed), -1.6, redraws=800, **truth)
    return tensors(sample, y, detected)


@pytest.mark.parametrize("share", [0.001, 0.2, 0.4])
def test_noise_density_and_censored_probability_agree(share):
    """The probability of falling below a limit must be the integral of the density up to that limit."""
    values = torch.linspace(-30.0, 0.9, 400001, dtype=torch.float64)
    mean, tau, share_ = torch.tensor(0.3, dtype=torch.float64), torch.tensor(0.7, dtype=torch.float64), torch.tensor(share, dtype=torch.float64)
    density, _ = noise_terms(values - mean, torch.zeros_like(values), tau, share_)
    _, below = noise_terms(torch.zeros(1, dtype=torch.float64), torch.tensor([0.9], dtype=torch.float64) - mean, tau, share_)
    assert float(torch.trapezoid(torch.exp(density), values)) == pytest.approx(float(torch.exp(below)), rel=1e-6)


def test_noise_without_outliers_is_the_normal_law():
    residual = torch.linspace(-8.0, 8.0, 101, dtype=torch.float64)
    tau, none = torch.tensor(0.7, dtype=torch.float64), torch.tensor(0.0, dtype=torch.float64)
    density, below = noise_terms(residual, residual, tau, none)
    normal = torch.distributions.Normal(torch.tensor(0.0, dtype=torch.float64), tau)
    assert torch.allclose(density, normal.log_prob(residual), atol=1e-10, rtol=0)
    assert torch.allclose(below, torch.special.log_ndtr(residual / 0.7), atol=1e-10, rtol=0)


@pytest.mark.parametrize("truth,low,high", [({}, 0.0, 0.03), ({"heavy": True}, 0.03, 0.4)])
def test_outlier_share_is_learned_from_the_data(truth, low, high):
    torch.set_num_threads(5)
    share = _fine_fit(_sample(4, **truth))["theta"][11]
    assert low <= share <= high


def test_saved_fits_are_never_reused_after_the_code_changes(tmp_path):
    """A resumed run may only pick up fits made by identical code and data."""
    files = [tmp_path / "model.py", tmp_path / "gate.py"]
    for path in files:
        path.write_text("version one")
    before = store_path("dev", 1000, files)
    assert store_path("dev", 1000, files) == before
    files[0].write_text("version two")
    assert store_path("dev", 1000, files) != before


def test_each_spacecraft_limit_is_estimated_from_its_own_detections():
    """The estimator is never told the limits; each spacecraft's comes from its weakest detection."""
    hidden = -1.6 + np.random.default_rng(5).normal(0, 0.5, 3)  # the first draw inside simulate()
    sample, y, detected = simulate(geometry(), np.random.default_rng(5), -1.6, redraws=800, craft_limit_sd=0.5)
    data = tensors(sample, y, detected)
    assert data["limit"].shape == data["y"].shape
    for craft in range(3):
        used = data["limit"][data["craft"] == craft].unique()
        assert used.numel() == 1
        assert hidden[craft] - 1e-6 <= float(used) <= hidden[craft] + 0.15


def _fine_fit(data):
    moved, nodes = on_device(data, integration_grid(), DEVICE)
    return fit_two_stage(moved, tuple(g.to(DEVICE) for g in start_grid()), nodes)


def test_two_stage_fit_reaches_the_direct_optimum():
    """The rough first stage may only change how fast the answer is found, not the answer."""
    torch.set_num_threads(5)
    data = _sample(1, centre_sd=20.0, width_sd=0.25)
    moved, nodes = on_device(data, integration_grid(), DEVICE)
    direct = fit(moved, nodes, robust=False)
    staged = _fine_fit(data)
    assert staged["loss"] == pytest.approx(direct["loss"], abs=0.02)
    assert staged["theta"][3] == pytest.approx(direct["theta"][3], abs=0.001)


def test_recovers_centre_spread_and_width_slope():
    torch.set_num_threads(5)
    data = _sample(2, centre_sd=20.0, s1=0.2)
    result = _fine_fit(data)
    assert result["theta"][3] == pytest.approx(0.2, abs=0.07)
    assert np.exp(result["theta"][7]) == pytest.approx(20.0, abs=9.0)
    assert 0.005 < result["se"][3] < 0.1


def test_spacecraft_offsets_are_estimated():
    torch.set_num_threads(2)
    data = _sample(3)
    shifted = dict(data)
    bump = torch.where(data["craft"] == 1, 0.6, 0.0).double()
    shifted["y"] = torch.where(data["detected"], data["y"] + bump, data["y"])
    shifted["limit"] = data["limit"]
    base_fit = fit(*on_device(data, start_grid(), DEVICE), robust=False)
    bumped = fit(*on_device(shifted, start_grid(), DEVICE), robust=False)
    assert bumped["theta"][8] > base_fit["theta"][8] + 0.15
