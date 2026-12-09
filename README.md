# PAINTER.jl

[![CI](https://github.com/DeVerMyst/PAINTER.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/DeVerMyst/PAINTER.jl/actions/workflows/CI.yml)
[![Docs](https://github.com/DeVerMyst/PAINTER.jl/actions/workflows/Docs.yml/badge.svg)](https://DeVerMyst.github.io/PAINTER.jl/dev/)
[![Coverage](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/DeVerMyst/PAINTER.jl/badges/coverage.json)](https://github.com/DeVerMyst/PAINTER.jl/actions/workflows/CI.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Julia 1.10+](https://img.shields.io/badge/Julia-1.10+-blue.svg)](https://julialang.org)

`PAINTER.jl` is a Julia implementation of **PAINTER**: Polychromatic opticAl INTErferometric Reconstruction software for optical interferometry.

---

## Features & Universal GPU Hardware Acceleration

- **Multi-Baseline & Multi-Wavelength ADMM Reconstruction**: Reconstructs 3D spatio-spectral image cubes ($N_x \times N_x \times N_\lambda$) from OIFITS files.
- **100% CPU Baseline (`gpu=false`)**: Preserves exact CPU execution using multi-core distributed processes.
- **Universal Multi-Vendor GPU Acceleration (`gpu=true` / `gpu="auto"`)**:
  - **NVIDIA CUDA**: Windows / Linux via `CUDA.jl`
  - **Apple Silicon**: macOS M1 / M2 / M3 / M4 via `Metal.jl`
  - **AMD ROCm**: Linux / Windows via `AMDGPU.jl`

---

## Usage

### Standard CPU Mode:
```julia
using PAINTER

# Default CPU execution
OIDATA, PDATA = PAINTER.painter(
    Folder = "src/OIFITS",
    nx = 64,
    nbitermax = 400,
    gpu = false
)
```

### Universal GPU Mode (NVIDIA CUDA / Apple Silicon / AMD):
```julia
using PAINTER
using CUDA # Or using Metal for Apple Silicon / using AMDGPU for AMD

# GPU Hardware Acceleration
OIDATA, PDATA = PAINTER.painter(
    Folder = "src/OIFITS",
    nx = 64,
    nbitermax = 400,
    gpu = true # Automatically detects active GPU device
)
```

---

## References

- **Schutz, A., Ferrari, A., Mary, D., Soulez, F., Thiébaut, E., Vannier, M.**  
  *PAINTER: a spatiospectral image reconstruction algorithm for optical interferometry*,  
  **J. Opt. Soc. Am. A**, Vol. 31, No. 11, pp. 2334–2345, 2014.
