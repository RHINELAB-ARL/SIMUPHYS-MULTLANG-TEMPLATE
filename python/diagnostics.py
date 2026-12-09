from __future__ import annotations

from typing import Sequence
import numpy as np


def relative_invariant_drift(values: np.ndarray) -> float:
    """Compute max |I(t) - I(0)| / max(|I(0)|, 1e-15) along a trajectory."""
    v = np.asarray(values, dtype=np.float64)
    denom = max(abs(float(v[0])), 1e-15)
    return float(np.max(np.abs(v - v[0])) / denom)


def empirical_convergence_order(dts: Sequence[float], errors: Sequence[float]) -> float:
    """Estimate empirical convergence order p in error ~ C * dt^p via log-log OLS."""
    log_dt = np.log(np.asarray(dts, dtype=np.float64))
    log_err = np.log(np.asarray(errors, dtype=np.float64))
    slope, _ = np.polyfit(log_dt, log_err, deg=1)
    return float(slope)
