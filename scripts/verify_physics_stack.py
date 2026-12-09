#!/usr/bin/env python3
"""Verify C++ toolchain, Python simulation basis, and Modelica/FMI tools."""

from __future__ import annotations

import importlib
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def main() -> int:
    print("=== C++ & Build Tools ===")
    for tool in ("g++", "clang++", "cmake", "ninja", "mpic++"):
        print(f"  {tool:10s}: {shutil.which(tool) or 'not found'}")

    print("\n=== Modelica & FMI Tools ===")
    for tool in ("omc", "OMEdit"):
        print(f"  {tool:10s}: {shutil.which(tool) or 'not found'}")
    for mod in ("OMPython", "fmpy", "DyMat"):
        try:
            importlib.import_module(mod)
            print(f"  {mod:10s}: installed")
        except Exception as exc:
            print(f"  {mod:10s}: unavailable ({exc})")

    print("\n=== Python Simulation Basis ===")
    for mod in ("numpy", "scipy", "sympy", "numba", "taichi", "pde", "skfem", "fipy", "nanobind", "pyvista", "h5py"):
        try:
            importlib.import_module(mod)
            print(f"  {mod:10s}: installed")
        except Exception as exc:
            print(f"  {mod:10s}: unavailable ({exc})")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
