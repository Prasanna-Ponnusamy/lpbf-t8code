# LPBF-AMR: Adaptive Mesh Refinement Simulation of Laser Powder Bed Fusion using t8code

[![C++20](https://img.shields.io/badge/C%2B%2B-20-blue.svg)]
[![MPI](https://img.shields.io/badge/MPI-Parallel-green.svg)]
[![t8code](https://img.shields.io/badge/t8code-4.x-orange.svg)]
[![License](https://img.shields.io/badge/license-MIT-blue.svg)]

---

## Overview

**LPBF-AMR** is a research-oriented finite-volume simulation framework for **Laser Powder Bed Fusion (LPBF)** built on the **t8code Adaptive Mesh Refinement (AMR)** library.

The solver models transient laser heating of a powder layer using dynamically adaptive Cartesian meshes with conservative energy integration. The implementation emphasizes numerical accuracy, reproducibility, and scalable scientific computing.

### Current Capabilities

- Adaptive Mesh Refinement (AMR)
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

The computational mesh dynamically follows the moving laser using **t8code**.

Current refinement criteria include:

- Distance to the laser beam
- Temperature threshold

Cells are refined only in regions requiring high spatial resolution while coarse cells are maintained elsewhere, significantly reducing computational cost.

---

## Energy-Conservative Enthalpy Formulation

Laser heating is integrated in **specific enthalpy space** rather than by directly updating the temperature.

For a volumetric heat source \(Q\) (W/m³), the specific enthalpy increment is

```math
\Delta h = \frac{Q\,\Delta t}{\rho}
```

where

- **Q** — volumetric laser heat source (W/m³)
- **Δt** — timestep (s)
- **ρ** — material density (kg/m³)
- **Δh** — increase in specific enthalpy (J/kg)

The temperature is recovered by inverting the material enthalpy relation

```math
T = h^{-1}(h)
```

using

```cpp
temperature_from_specific_enthalpy(...)
```

This conservative formulation guarantees that the energy added to each control volume is exactly equal to the integrated laser energy, even with temperature-dependent material properties.

Consequently, the solver provides

- Exact laser energy integration
- Conservative AMR transfer
- Machine-precision global energy conservation

### Typical Verification Result

```text
Final thermal energy   = 3.148918530031e-01 J
Integrated source      = 3.148918530031e-01 J
Actual laser increase  = 3.148918530030e-01 J

Relative balance error = -3.30 × 10⁻¹² %
```

---

## Heat Conduction

Current implementation includes

- Explicit finite-volume heat conduction
- Temperature-dependent thermal conductivity
- Temperature-dependent heat capacity
- Stable conduction subcycling

---

## Material Model

The current material model includes

### Substrate

- Density
- Temperature-dependent heat capacity
- Sensible enthalpy

### Powder

- Density
- Temperature-dependent heat capacity
- Sensible enthalpy

Planned extensions include

- Latent heat
- Phase change
- Radiation losses
- Convective boundary conditions

---

# Verification

The solver contains several built-in verification tools.

Current verification includes

- Energy conservation
- Laser source integration
- Enthalpy inversion
- Conservative AMR transfer
- Mesh convergence studies

Example verification output

```text
Final thermal energy   = 3.148918530031e-01 J
Integrated source      = 3.148918530031e-01 J
Actual laser increase  = 3.148918530030e-01 J

Relative balance error = -3.30 × 10⁻¹² %
```

This corresponds to machine-precision global energy conservation.

---

# Mesh Convergence

Uniform mesh convergence study

| Level | Cells | Maximum Temperature (K) |
|------:|------:|------------------------:|
| 3 | 512 | 824 |
| 4 | 4096 | 1201 |
| 5 | 32768 | 1411 |
| 6 | 262144 | 1485 |

The solution approaches mesh independence as the mesh is refined.

---

# Repository Structure

```text
lpbf-t8code
│
├── src/
│   ├── main.cxx
│   ├── amr.cxx
│   ├── laser.cxx
│   ├── conduction.cxx
│   ├── material.cxx
│   ├── verification.cxx
│   └── vtk_output.cxx
│
├── scripts/
│   ├── extract_results.py
│   ├── make_plots.py
│   ├── run_cases.py
│   └── paraview/
│
├── output/
├── figures/
├── mesh-study-results/
├── build/
└── CMakeLists.txt
```

---

# Building

## Requirements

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

Simulation results are written in VTK format and can be opened directly in **ParaView**.

Publication-quality figures can be generated using

```bash
pvpython scripts/paraview/render_publication.py
```

---

# Automated Workflow

Run benchmark cases

```bash
python scripts/run_cases.py
```

Generate convergence plots

```bash
python scripts/make_plots.py
```

Extract simulation statistics

```bash
python scripts/extract_results.py
```

---

# Numerical Methods

- Cell-centered finite-volume method
- Explicit Euler time integration
- Conservative AMR prolongation and restriction
- Enthalpy-based laser energy integration
- Temperature-dependent material properties
- Adaptive mesh refinement with t8code

---

# Current Status

## Implemented

- ✔ Adaptive mesh refinement
- ✔ Conservative AMR transfer
- ✔ Conservative laser energy integration
- ✔ Energy conservation verification
- ✔ Mesh convergence studies
- ✔ Automated plotting
- ✔ ParaView visualization workflow

## Planned

- Latent heat and phase change
- Melt pool tracking
- Radiation boundary conditions
- Convective boundary conditions
- Implicit heat conduction
- Parallel scaling studies
- Adaptive time stepping
- Multi-layer LPBF simulation

---

# Citation

If you use this software in scientific work, please cite this repository.

```text
Citation information will be added after publication.
```

---

# License

This project is distributed under the **MIT License**.

---

# Acknowledgements

This project is built on the following open-source libraries:

- **t8code**
- **p4est**
- **libsc**

The software is being developed as part of ongoing research into adaptive numerical methods for Laser Powder Bed Fusion and high-performance scientific computing.
