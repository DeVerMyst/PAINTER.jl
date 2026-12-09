# Examples & Demos

## Built-in Demos

`PAINTER.jl` includes ready-to-run demo scripts using pure-Julia `Plots.jl` visualization:

```julia
using PAINTER

painterdemo()           # Default AMBER polychromatic demo with save/load and warm start
painterdemo("bc04")     # Monochromatic Beauty Contest 2004 demo
painterdemo("gravity")  # GRAVITY polychromatic demo (with local OIFITS fallback)
painterdemo("matiss")   # MATISSE polychromatic demo (with local OIFITS fallback)
```

## Custom Single Execution (CPU)

```julia
using PAINTER

nx = 64
mask3D = mask(nx, round(Int, nx / 2 - 3); choice = "disk")

OIDATA, PDATA = painter(
    Folder = "src/OIFITS",
    FOV = 0.01,
    indwvl = 1:30,
    nx = nx,
    eps1 = 1e-4,
    eps2 = 1e-4,
    rho_y = 10.0,
    alpha = 1e4,
    beta = 1e5,
    rho_spat = 4.0,
    rho_ps = 4.0,
    lambda_spat = 1e-5,
    rho_spec = 0.5,
    lambda_spec = 1e-5,
    dptype = "sliding",
    dpprm = 5,
    mask3D = mask3D,
    aff = true,       # Enable pure-Julia live Plots.jl visualization
    nbitermax = 100,
    gpu = false
)
```

## GPU-Accelerated Execution

```julia
using PAINTER
using CUDA # Or Metal (Apple Silicon) / AMDGPU (AMD)

OIDATA, PDATA = painter(
    Folder = "src/OIFITS",
    nx = 64,
    nbitermax = 400,
    aff = false,
    gpu = true
)
```

## Warm Start & State Persistence

`PDATA` stores all auxiliary ADMM variables and Lagrange multipliers, allowing you to save, reload, and resume optimization from any iteration:

```julia
# Save current state
paintersave("checkpoint.jld2", PDATA, OIDATA)

# Reload and recompute NFFT plans
PDATA_loaded, OIDATA_loaded = painterload("checkpoint.jld2"; replan = true)

# Run additional iterations up to iteration 500 with plotting disabled
OIDATA_new, PDATA_new = painter(OIDATA_loaded, PDATA_loaded, 500, false)

# Export final 3D cube to FITS
painterfitsexport("reconstructed_cube.fits", PDATA_new, OIDATA_new)
```

## User-Defined Plot Function

When `aff = true`, `painter` calls `PlotFct(PDATA, OIDATA)` every `CountPlot` iterations.
You can provide any pure-Julia callback using `Plots.jl`:

```julia
using PAINTER
import Plots

function custom_plot(PDATA::PAINTER_Data, OIDATA::PAINTER_Input)
    x = PDATA.x
    s = PDATA.w .> 0.0
    gray_img = dropdims(sum(x .* s, dims = 3), dims = 3)
    p = Plots.heatmap(gray_img; yflip = false, aspect_ratio = :equal, title = "Gray Sum")
    display(p)
end

OIDATA, PDATA = painter(
    nx = 64,
    nbitermax = 50,
    aff = true,
    CountPlot = 10,
    PlotFct = custom_plot
)
```
