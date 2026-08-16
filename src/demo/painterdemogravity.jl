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
try
    using PyPlot
catch
    # PyPlot optional
end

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
    VMIN = minimum(X3D)
    VMAX = maximum(X3D)

    if isdefined(Main, :PyPlot)
        figure("3D Image Reconstruction ")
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
        n2 = 0
        for n in set
            n2+=1
            subplot(SubColumn, SubRow, n2)
            imshow( sqrt.( rotr90(X3D[:, :, n]))  , origin = "lower")
            titlestring = @sprintf("%2.4f µm", wvl[n2] * 1e6)
            title(titlestring)
            xticks([])
            yticks([])

            if( n2 == (length(set) + 1 - SubRow + count_x) )
                xticks(collect(pos .- 1), round.(Int, indpix[pos] .* 1000) )
                xlabel("FOV (mas)")
                count_x += 1
            end
            if( n2 == (1 + count_y * SubRow))
                yticks(collect(pos .- 1), round.(Int, indpix[pos] .* 1000) )
                ylabel("FOV (mas)")
                count_y += 1
            end
        end

        figure("Projection")
        clf()

        subplot(222); imshow(sqrt.(dropdims(mean(X3D, dims=1), dims=1)), origin = "lower", aspect="auto");
        yticks([])
        xlabel("channels")
        title("Spectrum 2")

        subplot(221); imshow(sqrt.(rotr90(dropdims(mean(X3D, dims=3), dims=3))), origin = "lower", aspect="auto");
        yticks(collect(pos .- 1), round.(Int, indpix[pos] .* 1000) )
        xticks([])
        ylabel("FOV (mas)")
        title("Gray")

        subplot(223); imshow(sqrt.(rotr90(dropdims(mean(X3D, dims=2), dims=2))), aspect="auto");
        xticks(collect(pos .- 1), round.(Int, indpix[pos] .* 1000) )
        xlabel("FOV (mas)")
        ylabel("channels")
        title("spectrum 1")
    end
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

aff = isdefined(Main, :PyPlot)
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
