@testset "I/O, Plotting & Core Math Utilities (painterio, painterplot, paintertools)" begin
    @testset "paintercubicroots & GPU/CPU fallback utilities" begin
        # Single real root (discriminant >= 0): x^3 + 3x - 4 = 0 -> x = 1
        r1 = PAINTER.paintercubicroots(3.0, 4.0)
        @test isapprox(r1, 1.0, atol=1e-10)

        # Three real roots (discriminant < 0): x^3 - 3x = 0 -> roots -sqrt(3), 0, sqrt(3)
        r3 = PAINTER.paintercubicroots(-3.0, 0.0)
        @test length(r3) == 3
        @test isapprox(sort(r3), [-sqrt(3), 0.0, sqrt(3)], atol=1e-10)

        # Fallback transfer helpers
        arr = [1.0, 2.0, 3.0]
        @test PAINTER.to_gpu(arr) === arr
        @test PAINTER.to_cpu(arr) === arr
        pd = PAINTER.painterdatainit()
        @test PAINTER.to_gpu_pdata(pd) === pd
        @test PAINTER.to_cpu_pdata(pd) === pd
    end

    @testset "costgradphi!, proxphase & proxv2!" begin
        Random.seed!()
        nb, nw = 3, 2
        closure = [1 2 3]
        H = PAINTER.phasetophasediff(closure, nw, nb, 1, 1, "all", 1)
        y_phi = ComplexF64[1.0 + 0.2im 0.9 - 0.1im; 0.8 + 0.3im 0.7 + 0.1im; 0.6 - 0.2im 0.5 + 0.4im]
        y_t = vec(y_phi)
        gam_t = abs.(y_t)
        phi_t = angle.(y_t)
        Xi = zeros(size(H, 1))
        K = ones(size(H, 1))
        g_phi = zeros(length(phi_t))
        fval = PAINTER.costgradphi!(phi_t .+ 0.05, g_phi, gam_t, phi_t, y_t, Xi, K, 1.0, 10.0, H)
        @test isfinite(fval)
        @test all(isfinite.(g_phi))

        y_out = PAINTER.proxphase(copy(y_phi), Xi, K, 10.0, 1.0, nb, nw, H)
        @test size(y_out) == (nb, nw)
        @test all(isfinite.(y_out))

        y_v2 = copy(y_phi)
        P = fill(0.5, nb, nw)
        W = fill(0.05, nb, nw)
        PAINTER.proxv2!(y_v2, P, W, 10.0, 1.0, nb, nw)
        @test size(y_v2) == (nb, nw)
        @test all(isfinite.(y_v2))
    end

    @testset "createsubplotindex (all branches 1..20)" begin
        expected = Dict(
            1 => (1, 1), 2 => (1, 2), 3 => (1, 3), 4 => (2, 2),
            5 => (2, 3), 6 => (2, 3), 7 => (2, 4), 8 => (2, 4),
            9 => (3, 3), 10 => (2, 5), 11 => (3, 4), 12 => (3, 4),
            13 => (3, 5), 14 => (3, 5), 15 => (3, 5), 16 => (4, 4),
            18 => (3, 6)
        )
        for (nw, exp_pair) in expected
            @test PAINTER.createsubplotindex(nw) == exp_pair
        end
        # Fallback branch (nw = 17, 25)
        c17, r17 = PAINTER.createsubplotindex(17)
        @test c17 * r17 >= 17
        c25, r25 = PAINTER.createsubplotindex(25)
        @test c25 * r25 >= 25
    end

    @testset "paintersave, painterload, painterfitsexport & painterplotfct" begin
        Random.seed!()
        OIDATA, PDATA = painter(
            nbitermax = 2, nx = 16, indfile = [1], indwvl = 1:4,
            FOV = 0.01, dptype = "all", aff = false, gpu = false
        )

        # Exercise pure-Julia Plots.jl painterplotfct (both w non-zero and w all zeros)
        p1, p2 = PAINTER.painterplotfct(PDATA, OIDATA)
        @test p1 !== nothing
        @test p2 !== nothing
        pd_zero_w = deepcopy(PDATA)
        pd_zero_w.w = zeros(size(PDATA.w))
        p1_z, p2_z = PAINTER.painterplotfct(pd_zero_w, OIDATA)
        @test p1_z !== nothing
        @test p2_z !== nothing

        mktempdir() do tmpdir
            # Save & Load with replan=true
            jld_path = joinpath(tmpdir, "test_state.jld2")
            paintersave(jld_path, PDATA, OIDATA)
            @test isfile(joinpath(tmpdir, "OIDATA_test_state.jld2"))
            @test isfile(joinpath(tmpdir, "PDATA_test_state.jld2"))

            pd_loaded, oi_loaded = painterload(jld_path; replan=true)
            @test oi_loaded.nx == OIDATA.nx
            @test oi_loaded.nw == OIDATA.nw
            @test isapprox(pd_loaded.x, PDATA.x)
            @test isapprox(pd_loaded.crit1, PDATA.crit1)
            @test length(pd_loaded.plan) == OIDATA.nw

            # Load with replan=false
            pd_noplan, oi_noplan = painterload(jld_path; replan=false)
            @test isempty(pd_noplan.plan)
            @test isapprox(pd_noplan.x, PDATA.x)

            # FITS export without forced WAVELENGTHS extension
            fits_path1 = joinpath(tmpdir, "export_regular.fits")
            painterfitsexport(fits_path1, PDATA, OIDATA; forceWvlExt=false)
            @test isfile(fits_path1)
            FITS(fits_path1) do f
                @test size(read(f[1])) == size(PDATA.x)
                hdr = read_header(f[1])
                @test hdr["CRPIX1"] == 1.0
                @test isapprox(hdr["CRVAL3"], minimum(OIDATA.wvl))
                @test length(f) >= 3
            end

            # FITS export with forceWvlExt=true
            fits_path2 = joinpath(tmpdir, "export_wvl.fits")
            painterfitsexport(fits_path2, PDATA, OIDATA; forceWvlExt=true)
            @test isfile(fits_path2)
            FITS(fits_path2) do f
                @test length(f) == 4
                wvl_read = read(f["WAVELENGTHS"], "WAVELENGTH")
                @test isapprox(wvl_read, OIDATA.wvl)
                crit1_read = read(f["INFO"], "crit1")
                @test isapprox(crit1_read, PDATA.crit1)
            end
        end
    end
end
