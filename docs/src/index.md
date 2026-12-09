# PAINTER.jl

`PAINTER.jl` is a pure [Julia](https://julialang.org) implementation of **PAINTER**: **P**olychromatic optic**A**l **INTE**rferometric **R**econstruction software for optical interferometry.

## Key Features

- **3D Spatio-Spectral ADMM Reconstruction**: Jointly reconstructs polychromatic image cubes ($N_x \times N_x \times N_\lambda$) from OIFITS optical interferometry datasets (squared visibilities, closure phases, and differential phases).
- **100% Pure Julia Stack**: No Python or Conda runtime dependencies — live visualization is powered natively by [`Plots.jl`](https://docs.juliaplots.org/) (GR backend) and controlled by the boolean flag `aff`.
- **CPU Baseline & Multi-Core Parallelism (`gpu = false`)**: Preserves exact multi-core CPU execution using `Distributed` and `SharedArrays`.
- **Optional Multi-Vendor GPU Acceleration (`gpu = true` / `gpu = "auto"`)**: Uses Julia 1.10 Package Extensions (`PAINTERCUDAExt`) and `KernelAbstractions.jl` without requiring GPU packages on CPU-only machines.

## Contents

- [Getting Started](installation.md): Requirements, installation, GPU setup, and parallel execution.
- [Functions](functions.md): Core reconstruction, I/O (`JLD2` & `FITS`), plotting, and mask helpers.
- [Variables & Structures](variables.md): Reference for `PAINTER_Input` (`OIDATA`), `PAINTER_Data` (`PDATA`), and ADMM parameters.
- [Examples & Demos](examples.md): Built-in demos, warm starts, GPU usage, and custom `PlotFct` callbacks.
- [Internals & Developer API](internals.md): Internal ADMM, OIFITS, matrix, initialization, and GPU helper functions.
- [Credits & References](credits.md): Authors, funding, MIT license, and scientific publications.
