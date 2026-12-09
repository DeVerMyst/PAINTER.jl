# Getting Started

## Requirements & Compatibility

`PAINTER.jl` is tested and fully compatible with **Julia 1.10 LTS** (and modern Julia 1.x releases).

All core dependencies are pure Julia packages (plus standard JLL binary artifacts) managed via `Project.toml`:

- [`OptimPackNextGen.jl`](https://github.com/emmt/OptimPackNextGen.jl): Quasi-Newton (`vmlmb`) solver for the phase proximal operator.
- [`OIFITS.jl`](https://github.com/emmt/OIFITS.jl): Support for OI-FITS v2 optical interferometry datasets.
- [`NFFT.jl`](https://github.com/JuliaMath/NFFT.jl): Non-equidistant Fast Fourier Transform.
- [`Wavelets.jl`](https://github.com/JuliaDSP/Wavelets.jl): Orthogonal discrete wavelet transforms for spatial regularization.
- [`FFTW.jl`](https://github.com/JuliaMath/FFTW.jl): Fast DCT/IDCT transforms for spectral regularization.
- [`FITSIO.jl`](https://github.com/JuliaAstro/FITSIO.jl): Reading FITS masks/initial estimates and exporting reconstructed cubes.
- [`JLD2.jl`](https://github.com/JuliaIO/JLD2.jl): Saving and loading `PAINTER` state structures (`OIDATA` and `PDATA`).
- [`Plots.jl`](https://docs.juliaplots.org/): Pure-Julia visualization (GR backend) when `aff = true`.
- [`KernelAbstractions.jl`](https://github.com/JuliaGPU/KernelAbstractions.jl): Hardware-agnostic GPU abstraction layer.

## Installation

Clone the repository, activate the environment, and instantiate dependencies from Julia 1.10+:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
```

To verify your installation by running the test suite:

```julia
using Pkg
Pkg.test()
```

## Basic Usage

Load the package from a Julia session:

```julia
using PAINTER

# Standard CPU execution (default: gpu = false, aff = false)
OIDATA, PDATA = painter(
    Folder = "src/OIFITS",
    nx = 64,
    nbitermax = 400,
    aff = false,
    gpu = false
)
```

Set `aff = true` to enable live pure-Julia plotting via `Plots.jl` every `CountPlot` iterations.

## Optional GPU Acceleration

GPU backends are loaded on demand via Julia 1.10 Package Extensions (`[weakdeps]`), so CPU-only machines do not need to install any GPU drivers or packages.

To run on a GPU, install the backend matching your hardware and load it before calling `painter(..., gpu = true)`:

- **NVIDIA CUDA** (Windows / Linux): `using CUDA`
- **Apple Silicon** (macOS M1/M2/M3/M4): `using Metal`
- **AMD ROCm** (Linux / Windows): `using AMDGPU`

```julia
using PAINTER
using CUDA # Or Metal / AMDGPU

OIDATA, PDATA = painter(
    Folder = "src/OIFITS",
    nx = 64,
    nbitermax = 400,
    gpu = true
)
```

## CPU Parallelization

Iteration steps of `PAINTER.jl` are parallelized using `Distributed` and `SharedArrays`.
To run across multiple CPU worker processes, start Julia with `-p`:

```bash
julia -p 4 --project=.
```

```julia
julia> using PAINTER
```

## `OptimPackNextGen` Options

The file `src/optpckpt.jl` defines the default `OptimPackNextGen.vmlmb` optimization parameters (`memsize`, `grtol`, `gatol`, `maxeval`, `maxiter`, line search) used by the phase proximal operator.
