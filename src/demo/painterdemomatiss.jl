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

matiss_dir = joinpath(@__DIR__, "matiss")
oifits_file = joinpath(matiss_dir, "matiss_bc2016.oifits")

if !isfile(oifits_file)
    if !isdir(matiss_dir)
        mkdir(matiss_dir)
    end
    try
        Downloads.download("http://www.opticalinterferometry.com/s/Object2-v3.oifits", oifits_file)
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
    SubRow  = 2
    SubColumn = 7

    X3D = x .* max.(0.0, w)
    VMIN = minimum(X3D)
    VMAX = maximum(X3D)

    if isdefined(Main, :PyPlot)
        figure("3D Image Reconstruction ")
        set = Int[]
        if nw == 250
          set = collect(1:10:250)
        elseif nw == 25
          set = collect(1:25)
        else
          set = collect(1:nw)
        end
        n2 = 0
        for n in set
            n2+=1
            subplot(SubColumn, SubRow, n2)
            imshow( sqrt.(sqrt.( X3D[:, :, n] .* max.(X3D[:, :, n], 0.0) )) , origin = "lower", vmin=VMIN, vmax=VMAX)
            titlestring = @sprintf("%2.4f µm", wvl[n2] * 1e6)
            title(titlestring)
            xticks([])
            yticks([])

            if( n == (nw + 1 - SubRow + count_x) )
                xticks(collect(pos .- 1), round.(Int, indpix[pos] .* 100000) ./ 100)
                xlabel("FOV (mas)")
                count_x += 1
            end
            if(n == (1 + count_y * SubRow))
                yticks(collect(pos .- 1), round.(Int, indpix[pos] .* 100000) ./ 100)
                ylabel("FOV (mas)")
                count_y += 1
            end
        end

        figure("Projection")

        subplot(223); imshow(dropdims(mean(X3D, dims=1), dims=1).', aspect="auto");
        xticks(collect(pos .- 1), round.(Int, indpix[pos] .* 100000) ./ 100)
        xlabel("FOV (mas)")
        ylabel("channels")
        title("spectrum 1")

        subplot(221); imshow(dropdims(mean(X3D, dims=3), dims=3), origin = "lower", aspect="auto");
        yticks(collect(pos .- 1), round.(Int, indpix[pos] .* 100000) ./ 100)
        xticks([])
        ylabel("FOV (mas)")
        title("Gray")

        subplot(222); imshow(dropdims(mean(X3D, dims=2), dims=2), origin = "lower", aspect="auto");
        yticks([])
        xlabel("channels")
        title("Spectrum 2")
    end
end

Folder = matiss_dir
savepath = joinpath(@__DIR__, "matiss_bc2016.jld2")

if !isdir(Folder) || isempty(filter(x -> occursin(r"\.(oifits|fits)$"i, x), readdir(Folder)))
    println("Using local default dataset from src/OIFITS...")
    Folder = joinpath(dirname(@__DIR__), "OIFITS")
end

dptype = "phase"
dpprm =  0

CountPlot = 5
nbitermax = 100

aff = isdefined(Main, :PyPlot)
admm = true

PlotFct = plotfunction

FOV = 0.4
nx = 64
indwvl = Int[]

rho_y = 10.0
rho_spat = .5
rho_ps   = .05
rho_spec = .05

alpha = 1e6
beta = 1e8

lambda_spat =  1e-3
lambda_spec = 1e-4
lambda_L1 = 0.01

epsilon = 1e-6

eps1 = 1e-3
eps2 = 1e-3

xinit3D = Float64[]
mask3D = PAINTER.mask(nx,round(Int, nx/2 - 2 ))

# initialize algorithm and run admm
OIDATA, PDATA = PAINTER.painter(nbitermax = nbitermax, nx = nx, lambda_spat = lambda_spat,
                        lambda_spec = lambda_spec, rho_y = rho_y, rho_spat = rho_spat,
                        rho_spec = rho_spec, rho_ps = rho_ps, alpha = alpha, beta = beta,
                        eps1 = eps1, eps2 = eps2, FOV = FOV, indwvl = indwvl, admm = admm,
                        PlotFct = PlotFct, aff = aff, dptype = dptype,
                        dpprm = dpprm, Folder = Folder, lambda_L1=lambda_L1)

# save data structure in .jld2 files
println("save results of matiss BC2016 data")
PAINTER.paintersave(savepath,PDATA,OIDATA)

# load data structure in .jld2 files
println("load results of matiss BC2016 data")
PDATA, OIDATA = PAINTER.painterload(savepath)

nothing
