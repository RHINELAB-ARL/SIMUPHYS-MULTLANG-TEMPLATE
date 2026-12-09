# Physics Simulation Stack (C++20 + Python + Modelica/FMI)

A rigorous, modular simulation environment and reference codebase covering three pillars:

1. **C++20 Libraries & Structures (`cpp/`)**
   - Modern CMake (`CMakeLists.txt` + `CMakePresets.json`) with optional `Eigen3::Eigen`, `Boost::boost`, `SUNDIALS`, `Kokkos::kokkos`, `OpenMP::OpenMP_CXX`, and `nanobind` zero-copy Python bindings.
   - Cache-friendly **Structure-of-Arrays (SoA)** particle container + $O(N)$ `SpatialHashGrid3D` neighbor search (`include/physim/soa_particles.hpp`).
   - 2D/3D `FieldGrid2D` with explicit Dirichlet/Neumann/Periodic boundary conditions and finite-difference stencils (`include/physim/field_grid.hpp`).
   - Symplectic **Velocity Verlet**, **4th-order Forest-Ruth**, and **Adaptive Dormand-Prince RK45** integrators (`include/physim/integrators.hpp`).

2. **Python Simulation Basis (`python/`)**
   - `integrators.py`: Symplectic (Velocity Verlet, Leapfrog, Ruth4) and RK4 integrators with invariant tracking.
   - `pde_solvers.py`: Method-of-Lines finite-difference & FFT spectral PDE solvers.
   - `diagnostics.py`: Energy/momentum drift and empirical convergence order $O(\Delta t^p)$ verification.
   - `fmi_coupled.py`: Official **FMPy** (`fmpy.simulate_fmu`) & **OMPython** (`ModelicaSystemOMC`) co-simulation wrappers.

3. **Modelica & FMI (`modelica/`)**
   - Standard Modelica 4.0.0 package hierarchy (`package.mo`, `Interfaces/`, `Components/`, `Systems/`).
   - `scripts/build_fmu.mos`: Official OpenModelica FMU 2.0/3.0 export script (`buildModelFMU`).
   - `scripts/run_ompython_sweep.py`: Parameter sweep via `OMPython` and `FMPy`.

## Quickstart

```bash
chmod +x install_physics_env.sh
./install_physics_env.sh --with-openmodelica   # Full C++ + Python + OpenModelica (omc)
```

For headless Python + C++ only (no sudo/apt):

```bash
./install_physics_env.sh --no-cpp-sys
```
