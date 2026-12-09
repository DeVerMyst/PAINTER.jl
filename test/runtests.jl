# Use headless GR backend for Plots.jl during automated tests
ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")

using PAINTER
using Test
using Random
using FITSIO
using Wavelets
using LinearAlgebra
using SparseArrays

@testset "PAINTER.jl Full Test Suite" begin
    include("test_types_and_init.jl")
    include("test_constmat.jl")
    include("test_oifits.jl")
    include("test_io_and_plot.jl")
    include("paintertest.jl")
end
