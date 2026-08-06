# LPBF-AMR: Adaptive Mesh Refinement Simulation of Laser Powder Bed Fusion using t8code

[![C++20](https://img.shields.io/badge/C%2B%2B-20-blue.svg)]
[![MPI](https://img.shields.io/badge/MPI-Parallel-green.svg)]
[![t8code](https://img.shields.io/badge/t8code-4.x-orange.svg)]
[![License](https://img.shields.io/badge/license-MIT-blue.svg)]

## Overview

LPBF-AMR is a research-oriented finite-volume simulation framework for Laser Powder Bed Fusion (LPBF) built on the **t8code adaptive mesh refinement (AMR)** library.

The solver models transient laser heating of a powder layer using adaptive Cartesian meshes and conservative energy integration. The implementation focuses on numerical accuracy, reproducibility, and scalable scientific computing.

Current capabilities include

- Adaptive mesh refinement (AMR)
- Conservative finite-volume heat conduction
- Gaussian volumetric laser heat source
- Temperature-dependent thermophysical properties
- Enthalpy-based laser energy integration
- Energy-conservative mesh refinement and coarsening
- VTK output for ParaView visualization
- MPI parallel execution
- Automated verification and mesh convergence studies

---

# Features

## Adaptive Mesh Refinement

The mesh dynamically follows the moving laser using t8code.

Current refinement criteria include

- Distance to laser beam
- Temperature threshold

The mesh is refined near the melt region while coarse cells are maintained elsewhere to reduce computational cost.

---

## Conservative Energy Formulation

The solver performs all laser heating updates in **specific enthalpy space**

\[
\Delta h = \frac{Q\,\Delta t}{\rho}
\]

Temperature is recovered through inversion of the enthalpy function.

This guarantees

- exact laser energy integration
- conservative AMR transfer
- negligible global energy error

Typical verification result

```
Relative balance error

≈ 5×10⁻¹² %
```

which is close to machine precision.

---

## Heat Conduction

- Explicit finite-volume conduction
- Temperature-dependent thermal conductivity
- Temperature-dependent heat capacity
- Stable subcycled conduction timestep

---

## Material Model

Current implementation includes

- substrate material
- powder material

with

- density
- heat capacity
- sensible enthalpy

Future versions will include

- latent heat
- phase change
- radiation losses
- convection boundary conditions

---

# Verification

The solver contains built-in verification tools.

Current verification includes

- energy conservation
- laser source integration
- enthalpy inversion
- AMR transfer verification
- mesh convergence studies

Example energy report

```
Final thermal energy   = 3.148918530031e-01 J
Integrated source      = 3.148918530031e-01 J
Actual laser increase  = 3.148918530030e-01 J

Relative balance error = -3.30×10⁻¹² %
```

---

# Mesh Convergence

Uniform mesh verification

| Level | Cells | Tmax (K) |
|-------:|-------:|---------:|
| 3 | 512 | 824 |
| 4 | 4096 | 1201 |
| 5 | 32768 | 1411 |
| 6 | 262144 | 1485 |

The solution approaches mesh independence as the mesh is refined.

---

# Repository Structure

```
lpbf-t8code
│
├── src/
│
├── output/
│
├── scripts/
│   ├── extract_results.py
│   ├── make_plots.py
│   ├── run_cases.py
│   └── paraview/
│
├── figures/
│
├── results/
│
├── tables/
│
└── CMakeLists.txt
```

---

# Building

Requirements

- C++20
- MPI
- CMake
- Ninja
- t8code
- p4est
- libsc

Configure

```bash
cmake -S . -B build \
    -G Ninja \
    -DCMAKE_BUILD_TYPE=Release
```

Compile

```bash
cmake --build build -j
```

---

# Running

Single process

```bash
mpirun -np 1 ./build/lpbf_mesh
```

Multiple processes

```bash
mpirun -np 8 ./build/lpbf_mesh
```

---

# Visualization

VTK output can be opened directly in ParaView.

Publication-quality figures can be generated automatically

```bash
pvpython scripts/paraview/render_publication.py
```

---

# Automated Workflow

Run all benchmark cases

```bash
python scripts/run_cases.py
```

Generate plots

```bash
python scripts/make_plots.py
```

Extract simulation statistics

```bash
python scripts/extract_results.py
```

---

# Numerical Methods

- Finite Volume Method
- Explicit Euler time integration
- Conservative AMR prolongation/restriction
- Enthalpy formulation
- Temperature-dependent material properties

---

# Current Status

Implemented

- ✔ Adaptive mesh refinement
- ✔ Conservative AMR transfer
- ✔ Conservative laser integration
- ✔ Energy verification
- ✔ Mesh convergence studies
- ✔ Automated plotting
- ✔ ParaView workflow

Planned

- Phase change
- Latent heat
- Melt pool tracking
- Radiation boundary conditions
- Convective boundary conditions
- Implicit conduction
- Parallel scaling studies
- Adaptive timestep control

---

# Citation

If you use this software in scientific work, please cite

```
(Repository citation to be added after publication.)
```

---

# License

MIT License

---

# Acknowledgements

This project is built on

- t8code
- p4est
- libsc

and is developed as part of ongoing research in adaptive numerical methods for Laser Powder Bed Fusion.
