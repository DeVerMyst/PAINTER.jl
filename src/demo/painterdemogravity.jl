###################################################################################
# Antony Schutz 2015, ANR - POLCA - 2016
# updated Antony Schutz 2026
###################################################################################
# NOTE: The original remote OIFITS sample dataset for the 2016 Beauty Contest (opticalinterferometry.com) is no longer accessible online.
# This script automatically falls back to using the local OIFITS dataset provided in src/OIFITS.

using PAINTER

using Printf
using Statistics
using Downloads
import Plots

gravity_dir = joinpath(@__DIR__, "gravity")
oifits_file = joinpath(gravity_dir, "gravity_bc2016.oifits")

if !isfile(oifits_file)
    if !isdir(gravity_dir)
        mkdir(gravity_dir)
    end
    try
        Downloads.download("http://www.opticalinterferometry.com/s/Object1-v3.oifits", oifits_file)
    catch e
        println("Note: Remote URL unavailable, falling back to local OIFITS dataset.")
    end
end

function plotfunction(PDATA::PAINTER.PAINTER_Data,OIDATA::PAINTER.PAINTER_Input)
    nx = OIDATA.nx
    nw = OIDATA.nw
    wvl = OIDATA.wvl
    FOV = OIDATA.FOV
    x = PDATA.x
    w = PDATA.w
    if sum(w)==0
      w = 1.0
    end
    indpix = range(-(FOV / 2), (FOV / 2), length = nx)
    pos = round.(Int, [1, round(Int,nx / 4), round(Int,nx / 2), round(Int,nx * 3 / 4), nx])

    count_y = 0
    count_x = 0
    SubRow  = 5
    SubColumn = 5

    X3D = x .* max.(0.0, w) .* max.(x, 0.0)
    tick_labels = string.(round.(Int, indpix[pos] .* 1000))

    set = Int[]
    if nw == 250
        set = collect(1:10:250)
    elseif nw == 25
        set = collect(1:25)
    elseif nw == 50
        set = collect(1:2:50)
    else
        set = collect(1:nw)
    end

    subplots = Any[]
    n2 = 0
    for n in set
        n2 += 1
        titlestring = @sprintf("%2.4f µm", wvl[n] * 1e6)

        xt = false
        xl = ""
        if n2 == (length(set) + 1 - SubRow + count_x)
            xt = (pos, tick_labels)
            xl = "FOV (mas)"
            count_x += 1
        end

        yt = false
        yl = ""
        if n2 == (1 + count_y * SubRow)
            yt = (pos, tick_labels)
            yl = "FOV (mas)"
            count_y += 1
        end

        push!(subplots, Plots.heatmap(
            sqrt.(max.(0.0, rotr90(X3D[:, :, n])));
            yflip = false,
            aspect_ratio = :equal,
            colorbar = false,
            title = titlestring,
            xticks = xt,
            yticks = yt,
            xlabel = xl,
            ylabel = yl,
            framestyle = :box,
            titlefontsize = 7
        ))
    end
    p1 = Plots.plot(subplots...; layout = (SubColumn, SubRow), plot_title = "3D Image Reconstruction")
    display(p1)

    p_gray = Plots.heatmap(
        sqrt.(max.(0.0, rotr90(dropdims(mean(X3D, dims = 3), dims = 3))));
        yflip = false, colorbar = false, yticks = (pos, tick_labels), xticks = false,
        ylabel = "FOV (mas)", title = "Gray", framestyle = :box
    )
    p_spec2 = Plots.heatmap(
        sqrt.(max.(0.0, dropdims(mean(X3D, dims = 1), dims = 1)));
        yflip = false, colorbar = false, yticks = false,
        xlabel = "channels", title = "Spectrum 2", framestyle = :box
    )
    p_spec1 = Plots.heatmap(
        sqrt.(max.(0.0, rotr90(dropdims(mean(X3D, dims = 2), dims = 2))));
        yflip = true, colorbar = false, xticks = (pos, tick_labels),
        xlabel = "FOV (mas)", ylabel = "channels", title = "spectrum 1", framestyle = :box
    )
    p_empty = Plots.plot(framestyle = :none, grid = false, legend = false)
    p2 = Plots.plot(p_gray, p_spec2, p_spec1, p_empty; layout = (2, 2), plot_title = "Projection")
    display(p2)

    return p1, p2
end

println("")
println("-----------------------------------------")
println("| Gravity - DEMO - Beauty Constest 2016 |")
println("-----------------------------------------")
println("")

nx = 64
indwvl = 1:5:250 # will plot 1/10

Folder = gravity_dir
savepath = joinpath(@__DIR__, "gravity_bc2016.jld2")

if !isdir(Folder) || isempty(filter(x -> occursin(r"\.(oifits|fits)$"i, x), readdir(Folder)))
    println("Using local default dataset from src/OIFITS...")
    Folder = joinpath(dirname(@__DIR__), "OIFITS")
    indwvl = 1:6:180
end

dptype = "phase"

CountPlot = 10
nbitermax = 400

aff = true
admm = true

PlotFct = plotfunction

FOV = 0.05

rho_y = 10.
rho_spat = 4.
rho_spec = .5
rho_ps =  rho_spat

epsilon = 1e-6

eps1 = 1e-3
eps2 = 1e-3

mask3D = PAINTER.mask(nx,round(Int, nx/2 - 2 ))
xinit3D = PAINTER.mask(nx,round(Int, nx/2  ))

# initialize algorithm and run admm
OIDATA, PDATA = PAINTER.painter(nbitermax = nbitermax, nx = nx,
  rho_y = rho_y, rho_spat = rho_spat,rho_spec = rho_spec, rho_ps = rho_ps,
  eps1 = eps1, eps2 = eps2, FOV = FOV, indwvl = indwvl,
  PlotFct = PlotFct, aff = aff, dptype = dptype, admm = admm,
  xinit3D = xinit3D, mask3D = mask3D, Folder = Folder)

# save data structure in .jld2 files
println("save results of gravity BC2016 data")
PAINTER.paintersave(savepath,PDATA,OIDATA)

# load data structure in .jld2 files
println("load results of gravity BC2016 data")
PDATA, OIDATA = PAINTER.painterload(savepath)

nothing
