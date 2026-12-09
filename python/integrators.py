from __future__ import annotations

from typing import Callable, Tuple
import numpy as np


def velocity_verlet_step(
    q: np.ndarray,
    v: np.ndarray,
    dt: float,
    accel_fn: Callable[[np.ndarray], np.ndarray],
    a: np.ndarray | None = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """2nd-order symplectic Velocity Verlet step."""
    a0 = accel_fn(q) if a is None else a
    v_half = v + 0.5 * dt * a0
    q_next = q + dt * v_half
    a1 = accel_fn(q_next)
    v_next = v_half + 0.5 * dt * a1
    return q_next, v_next, a1


def ruth4_step(
    q: np.ndarray,
    v: np.ndarray,
    dt: float,
    accel_fn: Callable[[np.ndarray], np.ndarray],
) -> Tuple[np.ndarray, np.ndarray]:
    """4th-order symplectic Forest-Ruth integrator for separable Hamiltonians."""
    theta = 1.3512071919596578
    c = (0.5 * theta, 0.5 * (1.0 - theta), 0.5 * (1.0 - theta), 0.5 * theta)
    d = (theta, 1.0 - 2.0 * theta, theta)

    qc, vc = q.copy(), v.copy()
    for s in range(3):
        qc = qc + c[s] * dt * vc
        vc = vc + d[s] * dt * accel_fn(qc)
    qc = qc + c[3] * dt * vc
    return qc, vc


def rk4_step(
    t: float,
    y: np.ndarray,
    dt: float,
    rhs_fn: Callable[[float, np.ndarray], np.ndarray],
) -> np.ndarray:
    """Classic 4th-order Runge-Kutta step for general ODEs y' = f(t, y)."""
    k1 = rhs_fn(t, y)
    k2 = rhs_fn(t + 0.5 * dt, y + 0.5 * dt * k1)
    k3 = rhs_fn(t + 0.5 * dt, y + 0.5 * dt * k2)
    k4 = rhs_fn(t + dt, y + dt * k3)
    return y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def simulate_hamiltonian(
    q0: np.ndarray,
    v0: np.ndarray,
    dt: float,
    n_steps: int,
    accel_fn: Callable[[np.ndarray], np.ndarray],
    method: str = "verlet",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Integrate a Hamiltonian trajectory and return (t, q_hist, v_hist)."""
    q = np.asarray(q0, dtype=np.float64).copy()
    v = np.asarray(v0, dtype=np.float64).copy()
    t_hist = np.arange(n_steps + 1, dtype=np.float64) * dt
    q_hist = np.empty((n_steps + 1, *q.shape), dtype=np.float64)
    v_hist = np.empty((n_steps + 1, *v.shape), dtype=np.float64)
    q_hist[0], v_hist[0] = q, v

    if method == "verlet":
        a = accel_fn(q)
        for i in range(1, n_steps + 1):
            q, v, a = velocity_verlet_step(q, v, dt, accel_fn, a=a)
            q_hist[i], v_hist[i] = q, v
    elif method == "ruth4":
        for i in range(1, n_steps + 1):
            q, v = ruth4_step(q, v, dt, accel_fn)
            q_hist[i], v_hist[i] = q, v
    else:
        raise ValueError(f"Unknown method '{method}'. Expected 'verlet' or 'ruth4'.")

    return t_hist, q_hist, v_hist
