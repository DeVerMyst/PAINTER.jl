#
# PAINTER.jl --
#
# Polychromatic opticAl INTErferometric Reconstruction software in Julia.
#
#------------------------------------------------------------------------------
#
# This file is part of PAINTER.jl which is licensed under the MIT "Expat"
# License:
#
# Copyright (C) 2015-2026, Antony Schutz, Andre Ferrari.
# Updated in 2026
#
#------------------------------------------------------------------------------
"""
    PAINTER

Polychromatic opticAl INTErferometric Reconstruction software in Julia.

Provides 3D spatio-spectral ADMM image reconstruction from optical interferometry
OIFITS datasets with multi-core CPU parallelism, optional multi-vendor GPU
acceleration (`gpu = true`), and pure-Julia visualization via `Plots.jl` (`aff = true`).
"""
module PAINTER
    using SharedArrays
    using Distributed
    using LinearAlgebra
    using SparseArrays
    using Statistics
    using SpecialFunctions
    using FFTW
    using Printf
    using Dates
    using JLD2
    using FITSIO
    using OIFITS
    using OptimPackNextGen
    using NFFT
    using Wavelets
    import Plots

    export painter, painterdemo, mask, paintersave, painterload, painterfitsexport, painterplotfct, WT

    include("paintertype.jl")

    export PAINTER_Input, PAINTER_Data

    include("paintertools.jl")
    include("painterio.jl")
    include("painteroifits.jl")
    include("painterconstmat.jl")
    include("paintercheckinit.jl")
    include("painterplot.jl")
    include("optpckpt.jl")
end

