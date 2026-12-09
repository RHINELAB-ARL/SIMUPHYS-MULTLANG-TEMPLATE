"""Python Physics Simulation Basis: Symplectic/RK Integrators, PDE Solvers, Diagnostics & FMI Coupling."""

from .integrators import rk4_step, ruth4_step, simulate_hamiltonian, velocity_verlet_step
from .pde_solvers import solve_heat_1d_mol, solve_burgers_1d_spectral
from .diagnostics import empirical_convergence_order, relative_invariant_drift

__all__ = [
    "rk4_step",
    "ruth4_step",
    "velocity_verlet_step",
    "simulate_hamiltonian",
    "solve_heat_1d_mol",
    "solve_burgers_1d_spectral",
    "empirical_convergence_order",
    "relative_invariant_drift",
]
