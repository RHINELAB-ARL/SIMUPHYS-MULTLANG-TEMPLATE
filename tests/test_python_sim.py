from __future__ import annotations

import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from python.diagnostics import empirical_convergence_order, relative_invariant_drift
from python.integrators import rk4_step, simulate_hamiltonian
from python.pde_solvers import solve_burgers_1d_spectral, solve_heat_1d_mol


def test_symplectic_harmonic_energy_conservation():
    q0 = np.array([1.0])
    v0 = np.array([0.0])
    _, q_h, v_h = simulate_hamiltonian(q0, v0, dt=0.01, n_steps=4000, accel_fn=lambda q: -q, method="ruth4")
    energy = 0.5 * (v_h[:, 0] ** 2 + q_h[:, 0] ** 2)
    assert relative_invariant_drift(energy) < 1e-8


def test_rk4_empirical_convergence_order():
    dts = [0.2, 0.1, 0.05]
    errs = []
    for dt in dts:
        n = int(round(1.0 / dt))
        y = np.array([1.0])
        for i in range(n):
            y = rk4_step(i * dt, y, dt, lambda _t, s: -s)
        errs.append(abs(float(y[0]) - np.exp(-1.0)))
    order = empirical_convergence_order(dts, errs)
    assert 3.9 <= order <= 4.15


def test_heat_1d_mol_decay():
    x = np.linspace(0.0, np.pi, 51)
    dx = x[1] - x[0]
    u0 = np.sin(x)
    t, u = solve_heat_1d_mol(u0, dx=dx, alpha=1.0, t_span=(0.0, 0.5), t_eval=np.array([0.5]))
    expected = np.exp(-0.5) * np.sin(x)
    np.testing.assert_allclose(u[-1], expected, atol=2e-3)


def test_burgers_spectral_boundedness():
    n = 64
    L = 2.0 * np.pi
    x = np.linspace(0.0, L, n, endpoint=False)
    u0 = np.sin(x)
    u_final = solve_burgers_1d_spectral(u0, length=L, nu=0.1, dt=0.002, n_steps=200)
    assert np.all(np.isfinite(u_final))
    assert np.max(np.abs(u_final)) <= 1.0 + 1e-6
