###################################################################################
# Antony Schutz 2015, ANR - POLCA - 2016
# updated Antony Schutz 2026
###################################################################################
using PAINTER
import Plots

function bc04plotfct(PDATA::PAINTER.PAINTER_Data, OIDATA::PAINTER.PAINTER_Input)
    nx = OIDATA.nx
    FOV = OIDATA.FOV
    x = PDATA.x
    w = PDATA.w
    if sum(w) == 0
        w = 1.0
    end

    indpix = range(-(FOV / 2), (FOV / 2), length = nx)
    pos = round.(Int, [1, round(Int, nx / 4), round(Int, nx / 2), round(Int, nx * 3 / 4), nx])
    tick_labels = string.(round.(Int, indpix[pos] .* 1000))
    X3D = dropdims(sqrt.(max.(0.0, x .* max.(0.0, w) .* max.(x, 0.0))), dims = 3)

    p = Plots.heatmap(
        rotr90(X3D);
        yflip = false,
        aspect_ratio = :equal,
        xticks = (pos, tick_labels),
        yticks = (pos, tick_labels),
        xlabel = "FOV (mas)",
        ylabel = "FOV (mas)",
        framestyle = :box
    )
    display(p)
    return p
end


# To change size of the simulation
# nx pixels

println("")
println(" -----------------------------------------")
println("| 1 Wavelength DEMO Beauty Constest 2004 |")
println(" -----------------------------------------")
println("")

Folder= joinpath(@__DIR__, "OIFITS_bc04")

savepath=joinpath(@__DIR__, "bc04.jld2")
CountPlot=25
nbitermax= 2000
PlotFct=bc04plotfct
aff = true
FOV = 0.05 * 1e-3 * 242


# pretty and working, maybe try to adjust a bit, but slowly :)
nx=256

rho_y    = .01
rho_spat = .001
rho_ps=rho_spat

lambda_spat=  .5 * 1e-4
lambda_L1 = 1e-3 * 2

rho_spec=0 # 1 wavelength -> No spectral regularization
epsilon=1e-6 # enough for the pb

## For fast result
xinit3D = PAINTER.mask( nx,round(Int, nx/3 ), choice="disk")
mask3D  = PAINTER.mask( nx,round(Int, nx/2 ))

# initialize algorithm and run admm
OIDATA, PDATA=PAINTER.painter(nbitermax=nbitermax,nx=nx,FOV=FOV,
  rho_y=rho_y, rho_spat=rho_spat,rho_spec=rho_spec,rho_ps=rho_ps,
  lambda_spat=lambda_spat, lambda_L1=lambda_L1,
  xinit3D=xinit3D,mask3D=mask3D,
  PlotFct=PlotFct,aff=aff,CountPlot=CountPlot,Folder=Folder)


# save data structure in .jld2 files
println("save results of BC2004 data")
PAINTER.paintersave(savepath,PDATA,OIDATA)

# load data structure in .jld2 files
println("load results of BC2004 data")
PDATA, OIDATA=PAINTER.painterload(savepath)


nothing
