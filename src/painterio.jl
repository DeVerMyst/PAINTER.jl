###################################################################################
# Antony Schutz 2015, ANR - POLCA - 2016
# updated Antony Schutz 2026
###################################################################################
## PAINTER Save and Load utilities
"""
    paintersave(savepath::String, PDATA::PAINTER_Data, OIDATA::PAINTER_Input)

Save `OIDATA` and `PDATA` asynchronously in parallel to two `JLD2` files named
`OIDATA_<file>` and `PDATA_<file>` in the directory of `savepath`.
Compatible with [`painterload`](@ref).
"""
function paintersave(savepath::String, PDATA::PAINTER_Data, OIDATA::PAINTER_Input)
    dir, file = splitdir(savepath)
    oidata_path = joinpath(dir, "OIDATA_" * file)
    pdata_path  = joinpath(dir, "PDATA_" * file)

    # Metaprogrammed dynamic field dictionary extraction
    oi_dict = Dict{String, Any}(string(f) => getproperty(OIDATA, f) for f in fieldnames(typeof(OIDATA)))
    p_dict  = Dict{String, Any}(string(f) => getproperty(PDATA, f) for f in fieldnames(typeof(PDATA)) if f != :plan)

    # Parallel asynchronous file write to disk
    @sync begin
        @async JLD2.save(oidata_path, oi_dict)
        @async JLD2.save(pdata_path, p_dict)
    end
end


"""
    PDATA, OIDATA = painterload(loadpath::String; replan::Bool = true)

Load `PDATA` and `OIDATA` asynchronously from `OIDATA_<file>` and `PDATA_<file>`
`JLD2` files previously written by [`paintersave`](@ref).

Set `replan = true` (default) to recompute NFFT plans so ADMM can be resumed via
[`painter`](@ref), or `replan = false` for fast read-only loading.
"""
function painterload(loadpath::String; replan::Bool=true)
    dir, file = splitdir(loadpath)
    oidata_path = joinpath(dir, "OIDATA_" * file)
    pdata_path = joinpath(dir, "PDATA_" * file)

    # Parallel asynchronous I/O read of both JLD2 files
    tmp_oi = Dict{String, Any}()
    tmp_p  = Dict{String, Any}()

    @sync begin
        @async tmp_oi = JLD2.load(oidata_path)
        @async tmp_p  = JLD2.load(pdata_path)
    end

    # Metaprogrammed field assignment for OIDATA
    OIDATA = painterinputinit()
    for field in fieldnames(typeof(OIDATA))
        fname = string(field)
        if haskey(tmp_oi, fname)
            setproperty!(OIDATA, field, tmp_oi[fname])
        end
    end

    # Metaprogrammed field assignment for PDATA
    PDATA = painterdatainit()
    for field in fieldnames(typeof(PDATA))
        field == :plan && continue
        fname = string(field)
        if haskey(tmp_p, fname)
            setproperty!(PDATA, field, tmp_p[fname])
        end
    end

    # Re-calculate NFFT plans if requested and coordinates exist
    if replan && !isempty(OIDATA.U) && !isempty(OIDATA.V)
        DegRd = 2.0 * pi / 360.0
        RadAs = 3600.0 / DegRd
        coef  = OIDATA.FOV / RadAs
        PDATA.plan = planarray_par(OIDATA.U * coef, OIDATA.V * coef, OIDATA.nx, OIDATA.nw)
    end

    return PDATA, OIDATA
end


# ################################################################
# Added by M. Vannier, 10 Apr. 2015, modified by J. Kluska, may 2015
# ################################################################

"""
    painterfitsexport(savepath::String, PDATA::PAINTER_Data, OIDATA::PAINTER_Input; forceWvlExt = false)

Export reconstructed 3D cube and diagnostics to a FITS file containing:

- **Primary HDU**: Reconstructed image cube `Array(PDATA.x)` with WCS header keywords.
- **`WAVELENGTHS` HDU**: Written when wavelength spacing is non-uniform (> 1% tolerance) or when `forceWvlExt = true`.
- **`INFO` HDU**: Regularization parameters (`mu_spat`, `mu_spec`, `epsilon`) and residuals (`crit1`, `crit2`).
- **`VIS` HDU**: Spatial frequencies (`U`, `V`), reconstructed visibilities (`VisRe`, `VisIm`), and wavelengths (`Wave`).
"""
function painterfitsexport(savepath::String, PDATA::PAINTER_Data, OIDATA::PAINTER_Input; forceWvlExt = false)
    # savepath : path + name of output file, including ".fits" extension
    # OIDATA : structure which contains all OIFITS information and user defined parameters.
    # PDATA : structure which contains output results and diagnostics
    # optional : forceWvlExt (default = false) : boolean to force the writing of a specific "WAVELENGTHS" extension.
    #            If "false", that extension is produced only if wavelengths have irregular spacing (within 1% precision).
    tol = 0.01
    w = vec(Float64.(OIDATA.wvl))
    dw = length(w) > 1 ? diff(w) : [0.0]
    mdw = mean(dw)
    write_wvl_ext = forceWvlExt || (length(w) > 1 && !all((dw .< mdw * (1.0 + tol)) .& (dw .> mdw * (1.0 - tol))))

    header = FITSHeader(
        ["CRPIX1", "CRPIX2", "CRPIX3", "CDELT1", "CDELT2", "CDELT3", "CRVAL1", "CRVAL2", "CRVAL3"],
        [1.0, 1.0, 1.0, float(OIDATA.FOV / OIDATA.nx), float(OIDATA.FOV / OIDATA.nx), float(mdw), 0.0, 0.0, float(minimum(w))],
        ["X ref pixel (R.A.)", "Y ref pixel (dec)", "wavelength ref pixel (R.A.)",
         "X increment (rad)", "Y increment (rad)", "wavelength increment (m)",
         "X minimum (rad): unknown", "Y minimum (rad): unknown", "wavelength minimum (m)"]
    )

    FITS(savepath, "w") do f
        write(f, Array(PDATA.x); header=header)

        if write_wvl_ext
            println(" ...Writing wavelength vector in WAVELENGTHS extension")
            write(f, Dict("WAVELENGTH" => w); units=Dict("WAVELENGTH" => "m"), name="WAVELENGTHS")
        end

        ncrit = max(length(PDATA.crit1), 1)
        crit1_vec = isempty(PDATA.crit1) ? [0.0] : Float64.(PDATA.crit1)
        crit2_vec = isempty(PDATA.crit2) ? [0.0] : Float64.(PDATA.crit2)
        write(f, Dict(
            "mu_spat" => fill(float(OIDATA.lambda_spat), ncrit),
            "mu_spec" => fill(float(OIDATA.lambda_spec), ncrit),
            "epsilon" => fill(float(OIDATA.epsilon), ncrit),
            "crit1"   => crit1_vec,
            "crit2"   => crit2_vec,
        ); name="INFO")

        if !isempty(OIDATA.U) && !isempty(PDATA.Fx)
            write(f, Dict(
                "U"     => Matrix{Float64}(OIDATA.U'),
                "V"     => Matrix{Float64}(OIDATA.V'),
                "VisRe" => Matrix{Float64}(real.(PDATA.Fx')),
                "VisIm" => Matrix{Float64}(imag.(PDATA.Fx')),
                "Wave"  => repeat(w, 1, OIDATA.nb),
            ); name="VIS")
        end
    end
end

