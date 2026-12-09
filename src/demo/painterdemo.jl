###################################################################################
# Antony Schutz 2015, ANR - POLCA - 2016
# updated Antony Schutz 2026
###################################################################################
using PAINTER
using Printf
using Statistics
import Plots

function plotfunction(PDATA::PAINTER.PAINTER_Data, OIDATA::PAINTER.PAINTER_Input)
    nx = OIDATA.nx
    nw = OIDATA.nw
    wvl = OIDATA.wvl
    FOV = OIDATA.FOV
    x = PDATA.x
    w = PDATA.w .> 0.0

    indpix = range(-(FOV / 2), (FOV / 2), length = nx)
    pos = round.(Int, [1, round(Int, nx / 4), round(Int, nx / 2), round(Int, nx * 3 / 4), nx])
    tick_labels = string.(round.(Int, indpix[pos] .* 100000) ./ 100)

    count_y = 0
    count_x = 0
    SubRow = 6
    SubColumn = 5
    subplots = Any[]

    indices = nw == 30 ? collect(1:nw) : collect(1:ceil(Int, nw / 30):nw)
    total_plots = length(indices)

    for (m, n) in enumerate(indices)
        img = x[:, :, n] .* max.(0.0, w[:, :, n])
        titlestring = @sprintf("%2.4f µm", wvl[n] * 1e6)

        xt = false
        xl = ""
        if m == (total_plots + 1 - SubRow + count_x)
            xt = (pos, tick_labels)
            xl = "FOV (mas)"
            count_x += 1
        end

        yt = false
        yl = ""
        if m == (1 + count_y * SubRow)
            yt = (pos, tick_labels)
            yl = "FOV (mas)"
            count_y += 1
        end

        push!(subplots, Plots.heatmap(
            img;
            yflip = false,
            aspect_ratio = :equal,
            colorbar = false,
            title = titlestring,
            xticks = xt,
            yticks = yt,
            xlabel = xl,
            ylabel = yl,
            framestyle = :box,
            titlefontsize = 7,
            guidefontsize = 6,
            tickfontsize = 5
        ))
    end

    p = Plots.plot(subplots...; layout = (SubColumn, SubRow))
    display(p)
    return p
end

PlotFct = plotfunction
FOV = 0.01
indwvl = 1:6:180

nx = 64

eps1 = 1e-4
eps2 = 1e-4

admm = true
aff = true     # set to false to disable live plotting

nbitermax = 1
savepath = joinpath(@__DIR__, "data.jld2")
dptype = "all"
dpprm = 5
Folder = ""
# first estimate is flat normalized (ones everywhere)
xinit3D = PAINTER.mask(nx, round(Int, nx/2 ) )
# initialize algorithm and run admm

rho_y = 10.
rho_spat = 4.
rho_ps = rho_spat
rho_spec = .5
lambda_L1 = 5*1e-3
nbitermax = 1

OIDATA, PDATA = PAINTER.painter(nbitermax = nbitermax, nx = nx, rho_y = rho_y,
                        rho_spat = rho_spat, lambda_L1 = lambda_L1,
                        rho_spec = rho_spec, rho_ps = rho_ps,
                        eps1 = eps1, eps2 = eps2, FOV = FOV, indwvl = indwvl, admm=admm,
                        PlotFct = PlotFct, aff = aff, dptype = dptype,
                        dpprm = dpprm, Folder = Folder, xinit3D = xinit3D)

# save data structure in .jld2 files
println("save data")
PAINTER.paintersave(savepath,PDATA,OIDATA)

# load data structure in .jld2 files
println("load data")
PDATA, OIDATA = PAINTER.painterload(savepath)

# Warm start of the algorithm to Iteration 100
nbitermax = 100
println("PAINTER: Warm Start")
OIDATA, PDATA = PAINTER.painter(OIDATA,PDATA,nbitermax,aff, PlotFct = PlotFct)

nothing
