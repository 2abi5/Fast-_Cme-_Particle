"""Bruno-Richardson base law with width and strength corrections, censored and selection-corrected."""

from __future__ import annotations

import math

import numpy as np
import torch

AU_KM = 149_597_870.7
RSUN_AU = 0.00465047
OMEGA_RAD_S = 2.972e-6
E_MEV = 25.0
OFFSET = 33.8 - 5.11 * math.log(E_MEV)
WIDTH = 40.5 - 0.52 * math.log(E_MEV)
SLOPE = 2.55e-3 * (E_MEV / 10.0) ** 9.01e-2
_NODES, _WEIGHTS = np.polynomial.hermite_e.hermegauss(24)
NODES = torch.tensor(_NODES, dtype=torch.float64)
LOG_WEIGHTS = torch.tensor(np.log(_WEIGHTS / _WEIGHTS.sum()), dtype=torch.float64)


def footpoint_shift(r_au, wind_km_s):
    """Longitude (deg) from spacecraft to its footpoint, Bruno & Richardson Eqs. 15-16."""
    source = 2.5 * RSUN_AU
    effective = source * (1.0 + np.log(r_au / source))
    return np.degrees(OMEGA_RAD_S * (r_au - effective) * AU_KM / wind_km_s)


def wrap(angle):
    return torch.remainder(angle + 180.0, 360.0) - 180.0


def connection_distance(data, offset):
    return wrap(data["shift"] - data["L"] - OFFSET - offset)


def mean_log_intensity(data, a, s, offset):
    """a and s are per-event corrections; data['event'] indexes them."""
    event = data["event"]
    width = WIDTH * torch.exp(s)[event]
    distance = connection_distance(data, offset)
    return SLOPE * data["speed"] + a[event] - distance ** 2 / (2.0 * width ** 2)


def negative_log_likelihood(data, a, s, offset, tau_event, tau_within, *, use_values: bool):
    mean = mean_log_intensity(data, a, s, offset).unsqueeze(1) + tau_event * NODES.unsqueeze(0)
    z_limit = (data["limit"] - mean) / tau_within
    censored = torch.special.log_ndtr(z_limit)
    if use_values:
        value = data["y"].unsqueeze(1)
        seen = -0.5 * ((value - mean) / tau_within) ** 2 - torch.log(tau_within) - 0.5 * math.log(2 * math.pi)
    else:
        seen = torch.special.log_ndtr(-z_limit)
    detected = data["detected"].unsqueeze(1)
    per_obs = torch.where(detected, seen, censored)
    events = int(data["n_events"])
    index = data["event"].unsqueeze(1).expand(-1, NODES.numel())
    joint = torch.zeros(events, NODES.numel(), dtype=torch.float64).scatter_add(0, index, per_obs)
    none = torch.zeros(events, NODES.numel(), dtype=torch.float64).scatter_add(0, index, censored)
    log_like = torch.logsumexp(joint + LOG_WEIGHTS, dim=1)
    log_none = torch.logsumexp(none + LOG_WEIGHTS, dim=1).clamp(max=-1e-12)
    log_any = torch.log(-torch.expm1(log_none))
    return -(log_like - log_any).sum()
