# Distributed TCAD — kTBSPcad

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![C++11](https://img.shields.io/badge/C%2B%2B-11-blue.svg)](https://isocpp.org/)
[![MPI](https://img.shields.io/badge/Parallel-MPI%20%2B%20OpenMP-green.svg)](https://www.intel.com/content/www/us/en/developer/tools/oneapi/mpi-library.html)
[![Docs](https://img.shields.io/badge/docs-GitHub%20Pages-brightgreen.svg)](https://mystous.github.io/Distributed_TCAD/)

A distributed-computing framework for simulating electronic properties of semiconductor nanostructures using tight-binding methods. It solves the Schrödinger-Poisson equations self-consistently on HPC clusters via MPI + OpenMP parallelization.

> **API Documentation:** [https://mystous.github.io/Distributed_TCAD/](https://mystous.github.io/Distributed_TCAD/)

---

## Table of Contents

- [Overview](#overview)
- [Features](#features)
- [Requirements](#requirements)
- [Build](#build)
- [Usage](#usage)
- [Architecture](#architecture)
- [Lanczos API](#lanczos-api)

---

## Overview

kTBSPcad computes the band structure and charge distribution of semiconductor nanodevices (nanowires, quantum dots, etc.) by:

1. Constructing a sparse tight-binding Hamiltonian matrix in 10-band k·p basis
2. Solving for eigenvalues and eigenvectors using the Lanczos algorithm
3. Iterating the Schrödinger-Poisson loop to self-consistency with Fermi-Dirac statistics

The computation scales to large HPC clusters through a two-level MPI strategy: distributed matrix-vector multiplication at Level 1, and parallel deflation groups for degenerate eigenvalue search at Level 2.

---

## Features

| Feature | Description |
|---------|-------------|
| Tight-binding Hamiltonian | 10-band k·p basis, on-site & off-site elements, periodic boundary conditions |
| Lanczos eigensolver | Selective reorthogonalization, spurious Ritz value filtering, convergence check |
| Degenerate eigenvalues | Multi-level MPI deflation groups for parallel degenerate eigenvalue search |
| Schrödinger-Poisson loop | Self-consistent charge density via Fermi-Dirac distribution |
| Poisson solver | Finite-difference + Conjugate Gradient method |
| Crystal structures | Zincblende (GaAs, InAs) and Cubic (Si) |
| Profiling | Optional PAPI cache performance counters, built-in timer |
| Xeon Phi | Optional Intel Xeon Phi coprocessor offloading |

---

## Requirements

| Dependency | Notes |
|------------|-------|
| Intel C++ Compiler (`icc` / `icpc`) | C++11 support required |
| Intel MPI | 5.0.2.044 or later (`mpiicc`, `mpiicpc`) |
| Intel MKL | LAPACK + BLACS (`-lmkl_intel_lp64`, `-lmkl_sequential`, `-lmkl_core`) |
| PAPI *(optional)* | Performance API for cache profiling |

---

## Build

Edit `make.inc` in each component directory to set your compiler and library paths, then:

```bash
# Build main TCAD solver  →  produces: ktbspcad  and  libktbsp.so
cd src/kTBSPcad
make all

# Build standalone Lanczos API library only
cd src/Lanczos_API
make all

# Clean build artifacts
make clean
```

Build output is copied to `src/kTBSPcad/Runs/`.

---

## Usage

```bash
# Schrödinger-Poisson self-consistent loop (default mode)
mpirun -n <N> ktbspcad <command_file>

# Tight-binding eigenvalue solver only
mpirun -n <N> ktbspcad elec <command_file>

# Schrödinger-Poisson solver (explicit)
mpirun -n <N> ktbspcad SP <command_file>

# Poisson equation solver only
mpirun -n <N> ktbspcad poisson <command_file>
```

`<command_file>` is a text file parsed by `CCommandFileParser` that specifies geometry, material, k-point, and solver parameters.

---

## Architecture

```
Project_main.cpp
├── elec    → CTBMS_Solver
│               └── CHamiltonianBuilder + CLanczosMethod
│
├── SP      → CSPLoop  (Schrödinger-Poisson self-consistent loop)
│               ├── CHamiltonianBuilder   builds sparse Hamiltonian (CSR)
│               ├── CLanczosMethod        eigenvalue / wavefunction solver
│               └── ConjugateGradientMethod  Poisson linear system
│
└── poisson → Solver
                └── ConjugateGradientMethod
```

### Key classes

| Class | Responsibility |
|-------|---------------|
| `CGeometricShape` | Nanostructure geometry; aggregates `CGeometricAtom` instances |
| `CHamiltonianBuilder` | Builds the CSR tight-binding Hamiltonian |
| `CLanczosMethod` | Lanczos iterations, reorthogonalization, convergence |
| `CSPLoop` | Schrödinger-Poisson iteration to self-consistency |
| `CMPIManager` | Two-level MPI communicator splitting, load balancing |
| `CMatrixOperation` | `CVector`, `CDMatrix`, `CCSR` linear algebra primitives |

**Supported materials:** `Si`, `GaAs`, `InAs`, and constituent atoms (`Ga`, `As`, `In`)
**Supported crystal structures:** Zincblende (`zb`), Cubic (`cubic`)

---

## Lanczos API

`src/Lanczos_API` builds `libktbsp.so`, a standalone shared library for distributed eigenvalue computation. See [`src/Lanczos_API/SRC/Api_main.cpp`](src/Lanczos_API/SRC/Api_main.cpp) for a complete working example.

```cpp
// 1. Set parameters
CLanczosLaunching::LANCZOS_PARAM param;
param.nFindingEigenValueCount        = 5;
param.nLanczosIterationCount         = 2000;
param.fConvergeceCriteria            = 1e-8;
param.fevMin                         = 0.7;
param.fevMax                         = 1.2;
param.nCheckEigenvalueInterval       = 100;
param.bDoSelectiveReorthogonalization = false;
param.nMPILevel                      = 1;
param.nFindingDegeneratedEVCount     = 1;

// 2. Set up MPI and load balancing
CMPIManager::SetMPIEnviroment(rank, ncpus);
CMPIManager::LoadBlancing(localRowCount);

// 3. Solve
CLanczosMethod::LPEIGENVALUE_RESULT result =
    CLanczosLaunching::LaunchingLanczos(&AMatrix, true, &param, true);

// 4. Release
CLanczosMethod::ReleaseResult(result, true);
AMatrix.Finalize();
```

