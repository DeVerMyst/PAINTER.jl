# Functions

## Main Function

### `painter`

`painter` is defined with two methods:

1. **Full initialization and execution** (keyword arguments):

```julia
OIDATA, PDATA = painter(;
    Folder = "",
    nbitermax = 1000,
    nx = 64,
    lambda_spat = 1e-3,
    lambda_spec = 1e-3,
    lambda_L1 = 1e-3,
    epsilon = 1e-6,
    rho_y = 10.0,
    rho_spat = 1.0,
    rho_spec = 1.0,
    rho_ps = 1.0,
    alpha = 1.0,
    beta = 1.0,
    dptype = "all",
    dpprm = 0,
    rho_y_gamma = 10.0,
    rho_y_xi = 10.0,
    Wvlt = [WT.db1, WT.db2, WT.db3, WT.db4, WT.db5, WT.db6, WT.db7, WT.db8, WT.haar],
    eps1 = 1e-6,
    eps2 = 1e-6,
    FOV = 4e-2,
    mask3D = [],
    xinit3D = [],
    indfile = [],
    indwvl = [],
    PlotFct = painterplotfct,
    aff = false,
    CountPlot = 10,
    admm = true,
    flux = 0,
    autoinit = "true",
    gpu = false
)
```

2. **Warm start from existing structures** (resume additional ADMM iterations):

```julia
OIDATA, PDATA = painter(OIDATA::PAINTER_Input, PDATA::PAINTER_Data, nbitermax::Int, aff::Bool; PlotFct = painterplotfct)
```

Both methods return two structures:

- `OIDATA::PAINTER_Input`: OIFITS measurements and user configuration parameters.
- `PDATA::PAINTER_Data`: Reconstructed 3D image cube, auxiliary ADMM variables, Lagrange multipliers, and convergence diagnostics.

---

## Auxiliary Functions

### `paintersave`

```julia
paintersave(savepath::String, PDATA::PAINTER_Data, OIDATA::PAINTER_Input)
```

Saves `OIDATA` and `PDATA` asynchronously in parallel to two `JLD2` files prefixed with `OIDATA_` and `PDATA_` in the directory of `savepath`.

```julia
paintersave("results/datafile.jld2", PDATA, OIDATA)
# Writes: results/OIDATA_datafile.jld2 and results/PDATA_datafile.jld2
```

### `painterload`

```julia
PDATA, OIDATA = painterload(loadpath::String; replan::Bool = true)
```

Loads `OIDATA` and `PDATA` asynchronously from the `OIDATA_` and `PDATA_` `JLD2` files created by `paintersave`.

- When `replan = true` (default), NFFT plans (`PDATA.plan`) are automatically recomputed so ADMM iterations can be resumed directly.
- Set `replan = false` for fast read-only loading (e.g., visualization or post-processing).

### `painterfitsexport`

```julia
painterfitsexport(savepath::String, PDATA::PAINTER_Data, OIDATA::PAINTER_Input; forceWvlExt = false)
```

Exports the reconstruction results to a FITS file containing:

- **Primary HDU**: Reconstructed 3D image cube `Array(PDATA.x)` with WCS header keywords (`CRPIX*`, `CDELT*`, `CRVAL*`).
- **`WAVELENGTHS` HDU** *(written automatically for non-uniform wavelength grids or when `forceWvlExt = true`)*: Wavelength vector in meters.
- **`INFO` HDU**: Regularization parameters (`mu_spat`, `mu_spec`, `epsilon`) and ADMM residuals (`crit1`, `crit2`).
- **`VIS` HDU**: Spatial frequencies (`U`, `V`), reconstructed complex visibilities (`VisRe`, `VisIm`), and wavelengths (`Wave`).

```julia
painterfitsexport("myfitsdata.fits", PDATA, OIDATA)
painterfitsexport("myfitsdata_wvl.fits", PDATA, OIDATA; forceWvlExt = true)
```

### `painterplotfct`

```julia
p1, p2 = painterplotfct(PDATA::PAINTER_Data, OIDATA::PAINTER_Input)
```

Pure-Julia default visualization callback using `Plots.jl` (GR backend). It is called automatically during ADMM iterations when `aff = true` (every `CountPlot` iterations).

- **Figure 1 (`p1`)**: Per-channel reconstructed images projected on the support/positivity constraint, laid out in an automatic subplot grid with FOV axes in milliarcseconds (`mas`).
- **Figure 2 (`p2`)**: Primal and dual ADMM residuals (`crit1`, `crit2`) and stopping thresholds (`eps1`, `eps2`) on a semilogarithmic scale.

### `mask`

```julia
M = mask(nx::Int, side::Int; choice = "square")
```

Creates a 2D binary support mask of size `nx × nx`:

- `choice = "square"` (default): Centered square with half-side length `side`.
- `choice = "disk"`: Centered disk with radius `side`.
- `side` must satisfy `side <= nx / 2`.
