###################################################################################
# Antony Schutz 2015, ANR - POLCA - 2016
# updated Antony Schutz 2026
###################################################################################
# Schutz, A., Ferrari, A., Mary, D., Soulez, F., Thiébaut, E., Vannier, M.
# PAINTER: a spatiospectral image reconstruction algorithm for optical interferometry
# J. Opt. Soc. Am. A, Vol. 31, N. 11, pp 2334--2345, 2014.
#
# PAINTER Output
#
###################################################################################
"""
    p1, p2 = painterplotfct(PDATA::PAINTER_Data, OIDATA::PAINTER_Input)

Default pure-Julia visualization callback using `Plots.jl` (GR backend), invoked
automatically during ADMM iterations when `aff = true`.

Displays and returns two `Plots.Plot` objects:
- `p1`: Reconstructed polychromatic image cube laid out on an automatic subplot grid with FOV axes in milliarcseconds (`mas`).
- `p2`: Primal and dual ADMM residuals (`crit1`, `crit2`) and thresholds (`eps1`, `eps2`) on a semilogarithmic scale.
"""
function painterplotfct(PDATA::PAINTER_Data, OIDATA::PAINTER_Input)
    x = PDATA.x
    if sum(PDATA.w) == 0
        w = ones(size(PDATA.w))
    else
        w = PDATA.w
    end

    crit1 = PDATA.crit1
    crit2 = PDATA.crit2
    eps1 = OIDATA.eps1
    eps2 = OIDATA.eps2
    wvl = OIDATA.wvl
    nx = OIDATA.nx
    nw = OIDATA.nw
    FOV = OIDATA.FOV
    SubColumn, SubRow = createsubplotindex(nw)

    indpix = range(-(FOV / 2), (FOV / 2), length = nx)
    @printf("stop crit, primal: %e (%e) \t dual %e (%e)\n", crit1[end], eps1, crit2[end], eps2)

    ###############################################################################
    # Reconstructed Cube (Pure Julia Plots.jl)
    ###############################################################################
    pos = round.(Int, [1, round(Int, nx / 4), round(Int, nx / 2), round(Int, nx * 3 / 4), nx])
    tick_labels = string.(round.(Int, indpix[pos] .* 100000) ./ 100)
    count_y = 0
    count_x = 0
    subplots = Any[]

    for n in 1:nw
        img = x[:, :, n] .* max.(0.0, w[:, :, n])
        titlestring = @sprintf("%2.4f µm", wvl[n] * 1e6)

        xt = false
        xl = ""
        if n == (nw + 1 - SubRow + count_x)
            xt = (pos, tick_labels)
            xl = "FOV (mas)"
            count_x += 1
        end

        yt = false
        yl = ""
        if n == (1 + count_y * SubRow)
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
            titlefontsize = 8,
            guidefontsize = 7,
            tickfontsize = 6
        ))
    end

    p1 = Plots.plot(subplots...; layout = (SubColumn, SubRow), plot_title = "Reconstructed Cube")
    display(p1)

    ###############################################################################
    # Primal and dual residuals plot (semilog)
    ###############################################################################
    label1 = "Primal Residual"
    label2 = "Dual Residual"
    label3 = "Primal Threshold"
    label4 = "Dual Threshold"

    c1 = max.(Float64.(crit1), 1e-30)
    c2 = max.(Float64.(crit2), 1e-30)
    e1 = fill(max(Float64(eps1), 1e-30), length(c1))
    e2 = fill(max(Float64(eps2), 1e-30), length(c2))

    p2 = Plots.plot(
        c1;
        color = :blue,
        label = label1,
        yscale = :log10,
        xlabel = "Iteration",
        ylabel = "Residual (semilog)",
        title = "Primal and Dual residual",
        legend = :topright,
        grid = true
    )
    Plots.plot!(p2, c2; color = :red, label = label2)
    Plots.plot!(p2, e1; linestyle = :dash, color = :blue, label = label3)
    Plots.plot!(p2, e2; linestyle = :dash, color = :red, label = label4)
    display(p2)

    return p1, p2
end

###################################################################################
# PLOT TOOLS
# ---------------------------------------------------------------------------------
# Automatic Subplot index creation
# (SubColumn,SubRow)= SubIndexPlot(nw::Integer)
"""
    createsubplotindex(nw::Integer) -> (SubColumn::Int, SubRow::Int)

Compute an automatic `(rows, columns)` subplot grid layout for displaying `nw`
spectral channels in [`painterplotfct`](@ref).
"""
function createsubplotindex(nw::Integer)
    if(nw == 1)
        SubColumn = 1
        SubRow = 1
    elseif(nw == 2)
        SubColumn = 1
        SubRow = 2
    elseif(nw == 3)
        SubColumn = 1
        SubRow = 3
    elseif(nw == 4)
        SubColumn = 2
        SubRow = 2
    elseif(nw == 5)
        SubColumn = 2
        SubRow = 3
    elseif(nw == 6)
        SubColumn = 2
        SubRow = 3
    elseif(nw == 7)
        SubColumn = 2
        SubRow = 4
    elseif(nw == 8)
        SubColumn = 2
        SubRow = 4
    elseif(nw == 9)
        SubColumn = 3
        SubRow = 3
    elseif(nw == 10)
        SubColumn = 2
        SubRow = 5
    elseif(nw == 11)
        SubColumn = 3
        SubRow = 4
    elseif(nw == 12)
        SubColumn = 3
        SubRow = 4
    elseif(nw == 13)
        SubColumn = 3
        SubRow = 5
    elseif(nw == 14)
        SubColumn = 3
        SubRow = 5
    elseif(nw == 15)
        SubColumn = 3
        SubRow = 5
    elseif(nw == 16)
        SubColumn = 4
        SubRow = 4
    elseif(nw == 18)
        SubColumn = 3
        SubRow = 6
    else
        println(" Automatic subplot")
        SubColumn = round(Int, sqrt(nw))
        SubRow = round(Int, .5 + sqrt(nw))
    end
    return Int(SubColumn), Int(SubRow)
end
