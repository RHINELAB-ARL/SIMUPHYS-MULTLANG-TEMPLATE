from __future__ import annotations

from typing import Tuple
import numpy as np
from scipy.integrate import solve_ivp


def solve_heat_1d_mol(
    u0: np.ndarray,
    dx: float,
    alpha: float,
    t_span: Tuple[float, float],
    t_eval: np.ndarray | None = None,
    method: str = "BDF",
) -> Tuple[np.ndarray, np.ndarray]:
    """Method-of-Lines 1D Heat equation (u_t = alpha * u_xx) with Dirichlet zero BCs."""
    u0 = np.asarray(u0, dtype=np.float64)
    inv_dx2 = alpha / (dx * dx)

    def rhs(_t: float, u: np.ndarray) -> np.ndarray:
        du = np.zeros_like(u)
        du[1:-1] = inv_dx2 * (u[2:] - 2.0 * u[1:-1] + u[:-2])
        return du

    sol = solve_ivp(rhs, t_span, u0, method=method, t_eval=t_eval, rtol=1e-7, atol=1e-9)
    if not sol.success:
        raise RuntimeError(f"Heat 1D solver failed: {sol.message}")
    return sol.t, sol.y.T


def solve_burgers_1d_spectral(
    u0: np.ndarray,
    length: float,
    nu: float,
    dt: float,
    n_steps: int,
) -> np.ndarray:
    """Periodic 1D viscous Burgers' equation via pseudo-spectral FFT + RK4."""
    u = np.asarray(u0, dtype=np.float64).copy()
    n = u.size
    k = 2.0 * np.pi * np.fft.rfftfreq(n, d=length / n)

    def rhs(u_phys: np.ndarray) -> np.ndarray:
        u_hat = np.fft.rfft(u_phys)
        ux = np.fft.irfft(1j * k * u_hat, n=n)
        uxx = np.fft.irfft(-(k ** 2) * u_hat, n=n)
        return -u_phys * ux + nu * uxx

    for _ in range(n_steps):
        k1 = rhs(u)
        k2 = rhs(u + 0.5 * dt * k1)
        k3 = rhs(u + 0.5 * dt * k2)
        k4 = rhs(u + dt * k3)
        u = u + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return u
