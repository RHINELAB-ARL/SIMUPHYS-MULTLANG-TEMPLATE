#!/usr/bin/env python3
"""Parameter sweep using OMPython (ModelicaSystemOMC) and FMPy."""

from __future__ import annotations

from pathlib import Path


def run_ompython_sweep(damping_values: list[float]) -> None:
    from OMPython import ModelicaSystemOMC

    modelica_dir = Path(__file__).resolve().parent.parent
    mod = ModelicaSystemOMC(
        fileName=str(modelica_dir / "Systems" / "CoupledThermoMechanical.mo"),
        modelName="PhysSim.Systems.CoupledThermoMechanical",
        lmodel=["Modelica"],
    )
    for c_val in damping_values:
        mod.setParameters([f"c={c_val}"])
        mod.simulate()
        t, x, temp = mod.getSolutions(["time", "x_out", "T_out"])
        print(f"c={c_val:.2f} -> final x={x[-1]:.5f} m, final T={temp[-1]:.4f} K (t_end={t[-1]:.1f}s)")


if __name__ == "__main__":
    run_ompython_sweep([0.2, 0.8, 2.0])
