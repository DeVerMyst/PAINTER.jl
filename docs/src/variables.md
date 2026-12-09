```@meta
CurrentModule = PAINTER
```

# Variables & Structures

## Core Data Structures

The following structure references are extracted automatically from the source code:

```@docs
PAINTER_Input
PAINTER_Data
```

---

All parameters of [`painter`](@ref) have default values. Calling:

```julia
OIDATA, PDATA = painter()
```

runs `PAINTER` with all default settings on the bundled sample OIFITS dataset.

## Control Arguments

These arguments control execution and display outside of `OIDATA`:

- `nbitermax`: Maximum number of ADMM iterations. Default: `1000`.
- `aff`: Boolean flag enabling live pure-Julia plots via `Plots.jl`. Default: `false`.
- `admm`: If `false`, only initializes `OIDATA` and `PDATA` without running ADMM iterations. Default: `true`.
- `CountPlot`: Display interval (in iterations) when `aff = true`. Default: `10`.

## User Parameters in `OIDATA` (`PAINTER_Input`)

### Execution & Hardware

- `PlotFct`: Callback function executed every `CountPlot` iterations when `aff = true`. Must accept `(PDATA::PAINTER_Data, OIDATA::PAINTER_Input)`. Default: `painterplotfct`.
- `gpu`: GPU hardware acceleration option (`false`, `true`, or `"auto"`). When `false`, the exact multi-core CPU pipeline is used. Default: `false`.

### Automatic Initialization

- `autoinit`: When `"true"`, automatically rescales `alpha`, `beta`, `rho_y_gamma`, `rho_y_xi`, `lambda_spat`, `lambda_spec`, the data flux normalization, and the initial image power per spectral channel. Default: `"true"`.

### Data & Image Geometry

- `Folder`: Path to the folder containing `.fits` / `.oifits` files. If empty or non-existent, falls back to the bundled `src/OIFITS` dataset.
- `indfile`: Vector of 1-based indices selecting a subset of files in `Folder` (alphabetical order). Default: `[]` (all files).
- `indwvl`: Vector/range of 1-based wavelength channel indices to reconstruct. Default: `[]` (all channels).
- `nx`: Side length of the reconstructed image in pixels (`nx × nx`). Default: `64`.
- `FOV`: Field of view in arcseconds. Default: `4e-2`.
- `mask3D`: Support constraint mask. Accepts a FITS file path (`String`), a 1D/2D/3D `Array`, or `[]` (no support constraint, positivity only). Can be generated with `mask(...)`.
- `xinit3D`: Initial object estimate (or complex visibilities). Accepts a FITS file path (`String`), a 1D/2D/3D `Array`, or `[]` (centered Dirac impulse at each wavelength).
- `dptype`: Differential phase difference operator, parameterized by `dpprm`:
  - `"all"`: Differences between channel 1 and all other channels (default).
  - `"diag"`: Differences between consecutive channels (`1-2`, `2-3`, ...).
  - `"ref"`: Differences relative to reference channel `dpprm`.
  - `"frame"`: Non-overlapping windows of size `dpprm`.
  - `"sliding"`: Sliding windows of size `dpprm`.
  - `"phase"`: Direct complex visibility phases (identity operator).

### ADMM & Regularization Parameters

- `alpha`: Weight for squared visibility data fidelity. Default: `1.0`.
- `beta`: Weight for phase (closure + differential) data fidelity. Default: `1.0`.
- `lambda_spat`: Spatial wavelet regularization weight. Default: `1e-3`.
- `lambda_spec`: Spectral DCT regularization weight. Default: `1e-3`.
- `lambda_L1`: $\ell_1$ sparsity weight on the reconstructed image. Default: `1e-3`.
- `epsilon`: Ridge/Tikhonov regularization parameter. Default: `1e-6`.
- `rho_y`: ADMM penalty parameter for data fidelity. Default: `10.0`.
- `rho_y_gamma`: ADMM penalty parameter for squared visibility splitting. Default: `10.0`.
- `rho_y_xi`: ADMM penalty parameter for phase difference splitting. Default: `10.0`.
- `rho_spat`: ADMM penalty for spatial regularization (`0` to disable). Default: `1.0`.
- `rho_spec`: ADMM penalty for spectral regularization (`0` to disable). Default: `1.0`.
- `rho_ps`: ADMM penalty for positivity/support constraint (`0` to disable). Default: `1.0`.
- `Wvlt`: Vector of orthogonal wavelet bases from `Wavelets.jl`. Default: `[WT.db1, WT.db2, WT.db3, WT.db4, WT.db5, WT.db6, WT.db7, WT.db8, WT.haar]`.
- `eps1`: Stopping threshold for the primal residual. Default: `1e-6`.
- `eps2`: Stopping threshold for the dual residual. Default: `1e-6`.

## Extracted OIFITS Fields in `OIDATA`

- `nb`: Number of baselines per wavelength.
- `nw`: Number of spectral channels.
- `wvl`: Mean effective wavelength vector (meters).
- `U`, `V`: Spatial frequency matrices (`nb × nw`).
- `P`, `W`: Squared visibility and error matrices (`nb × nw`).
- `T3`, `T3err`: Closure phase and error matrices (radians).
- `DP`, `DPerr`: Differential phase and error matrices (radians).
- `Xi`, `K`: Dictionaries of phase differences and Von Mises weights per independent closure cluster.

## Reconstruction Outputs in `PDATA` (`PAINTER_Data`)

- `PDATA.x`: Reconstructed 3D image cube (`nx × nx × nw`).
- `PDATA.w`: Positivity and support-constrained cube (`PDATA.x .* (PDATA.w .> 0)`).
- `PDATA.Fx`: Non-uniform Fourier transform of `PDATA.x` (`nb × nw`).
- `PDATA.H`: Dictionary of sparse phase-to-phase-difference matrices per cluster.
- `PDATA.crit1`: History of primal residuals.
- `PDATA.crit2`: History of dual residuals.
- `PDATA.ind`: Current iteration count.
