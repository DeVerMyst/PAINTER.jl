###################################################################################
# Antony Schutz 2015, ANR - POLCA - 2016
# updated Antony Schutz 2026
###################################################################################
## PAINTER Save and Load utilities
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

function painterfitsexport(savepath::String, PDATA::PAINTER_Data, OIDATA::PAINTER_Input; forceWvlExt = false)
    #  savepath : path + name of ouput file, including ".fits" extension
    # OIDATA :  structure which contains all OIFITS information and user defined parameters.
    # PDATA :  structure which contains output results and diagnostics
    # optional : forceWvlExt (default = false) : boolean to force the writing of a specific "WAVELENGTH" extension.
    #            If "false", that extension is produced only if wavelengths have irregular spacing (within 1% precision).
    # EX:
    #  painterfitsexport("~/my_PAINTER/my_file.fits", PDATA, OIDATA)
    #  painterfitsexport("~/my_PAINTER/my_file.fits", PDATA, OIDATA; forceWvlExt = true)

    # test: write specific wavelength extension or not ?
    # Yes if irregular spacing between wvl or if forceWvlExt = true
    # otherwise: only specify the first wvl and increment in main header
    tol = 0.01    # tolerance = +- 1% on diff(wavelength):
    w = OIDATA.wvl
    write_wvl_ext =  !all( ( diff(w) .< mean(diff(w) * (1.0 + tol)) ) & ( diff(w) .> mean(diff(w)* (1.0 - tol) )) ) | (forceWvlExt)

    f = FITS(savepath, "w")
    write(f, Array(PDATA.x))

    # to be added in main header:
    fits = f.fitsfile
    in_header = [ [ "CRPIX1", 1, "X ref pixel (R.A.)"],
                [ "CRPIX2", 1, "Y ref pixel (dec)"],
                [ "CRPIX3", 1, "wavelength ref pixel (R.A.)"],
                [ "CDELT1", OIDATA.FOV/OIDATA.nx, "X increment (rad)"],
                [ "CDELT2", OIDATA.FOV/OIDATA.nx, "Y increment (rad)"],
                [ "CDELT3", mean(diff(w)), "wavelength increment (m)"],
                [ "CRVAL1", 0, "X minimum (rad): unknown"],
                [ "CRVAL2", 0, "Y minimum (rad): unknown"],
                [ "CRVAL3", minimum(w), "wavelength minimum (m)"]];
    for i in 1:3:size(in_header)[1]
        fits_write_key(fits, string(in_header[i]), float(in_header[i + 1]), string(in_header[i + 2]))
    end

    # make specific wavelength extension :
    if (write_wvl_ext)
      print(" ...Writing wavelength vector in main header")
      coldefs = [("WAVELENGTH", "1D", "m")];
      fits_create_binary_tbl(fits, size(w)[1], coldefs, "WAVELENGTHS")
close(f)
      fits_write_col(fits::FITSFile, Float64, 1::Integer, 1::Integer, 1::Integer, w)
    end

    # make "INFO" extension (actual content to be discussed)
    coldefs = [ ("mu_spat", "1D", ""), # PDATA.lambda_spat
                ("mu_spec", "1D", ""), # PDATA.lambda_spec
                ("epsilon", "1D", ""), # PDATA.epsilon
                ("crit1", "1D", ""),   # PDATA.crit1
                ("crit2", "1D", "") ]; # PDATA.crit1
    fits_create_binary_tbl(fits, 1, coldefs, "INFO")

    # vector of scalar values for successive columns of "INFO". Should match the description in coldefs
    info_values = [OIDATA.lambda_spat, OIDATA.lambda_spec, OIDATA.epsilon, PDATA.crit1, PDATA.crit2]

    #JKL PART
    for i in 1:size(PDATA.crit1)[1]
    	fits_write_col(fits::FITSFile, 1::Integer, i::Integer, 1::Integer, [info_values[1]])
    	fits_write_col(fits::FITSFile, 2::Integer, i::Integer, 1::Integer, [info_values[2]])
    	fits_write_col(fits::FITSFile, 3::Integer, i::Integer, 1::Integer, [info_values[3]])
    end
    fits_write_col(fits::FITSFile, 4::Integer, 1::Integer, 1::Integer, [PDATA.crit1])
    fits_write_col(fits::FITSFile, 5::Integer, 1::Integer, 1::Integer, [PDATA.crit2])

    coldefs2 = [ ("U", "2D", ""), # OIDATA.U
                ("V", "2D", ""), # OIDATA.V
                ("VisRe", "2D", ""), # PDATA.Fx.re
                ("VisIm", "2D", ""), # PDATA.Fx.im
		("Wave","2D", "")];   # OIDATA.wvl
    fits_create_binary_tbl(fits, 1, coldefs2, "VIS")

    for i = 1:OIDATA.nb
	    fits_write_col(fits::FITSFile, 1::Integer, i::Integer, 1::Integer, [OIDATA.U[i,:]])
	    fits_write_col(fits::FITSFile, 2::Integer, i::Integer, 1::Integer, [OIDATA.V[i,:]])
	    fits_write_col(fits::FITSFile, 3::Integer, i::Integer, 1::Integer, [real(PDATA.Fx[i,:])])
	    fits_write_col(fits::FITSFile, 4::Integer, i::Integer, 1::Integer, [imag(PDATA.Fx[i,:])])
	    fits_write_col(fits::FITSFile, 5::Integer, i::Integer, 1::Integer, [OIDATA.wvl])
    end

close(f)
end

