@testset "Types, Masks & Initialization (paintertype & paintercheckinit)" begin
    @testset "Struct initializers & checkPack" begin
        @test PAINTER.checkPack() == true

        oi = PAINTER.painterinputinit()
        @test oi isa PAINTER_Input
        @test oi.nx == 0
        @test oi.gpu == false

        pd = PAINTER.painterdatainit()
        @test pd isa PAINTER_Data
        @test pd.ind == 0
        @test pd.count == 1
    end

    @testset "mask generation" begin
        m_sq = PAINTER.mask(16, 4; choice="square")
        @test size(m_sq) == (16, 16)
        @test m_sq[8, 8] == 1.0
        @test m_sq[1, 1] == 0.0

        m_dk = PAINTER.mask(16, 4; choice="disk")
        @test size(m_dk) == (16, 16)
        @test m_dk[8, 8] == 1.0
        @test m_dk[1, 1] == 0.0

        @test_throws ErrorException PAINTER.mask(16, 9; choice="square")
    end

    @testset "checkmask dimensions" begin
        nx, nw = 8, 3
        # Empty -> default ones
        m0 = PAINTER.checkmask([], nx, nw)
        @test size(m0) == (nx, nx, nw)
        @test all(m0 .== 1.0)

        # 1D valid & invalid
        m1 = PAINTER.checkmask(ones(nx * nx), nx, nw)
        @test size(m1) == (nx, nx, nw)
        @test_throws ErrorException PAINTER.checkmask(ones(nx), nx, nw)

        # 2D gray (nx x nx), 2D multi-color (nx^2 x nw), and invalid
        m2_gray = PAINTER.checkmask(ones(nx, nx), nx, nw)
        @test size(m2_gray) == (nx, nx, nw)
        m2_col = PAINTER.checkmask(ones(nx * nx, nw), nx, nw)
        @test size(m2_col) == (nx, nx, nw)
        @test_throws ErrorException PAINTER.checkmask(ones(nx + 1, nx), nx, nw)

        # 3D valid & invalid
        m3 = PAINTER.checkmask(ones(nx, nx, nw), nx, nw)
        @test size(m3) == (nx, nx, nw)
        @test_throws ErrorException PAINTER.checkmask(ones(nx, nx, nw + 1), nx, nw)
    end

    @testset "checkinit variants & FITS file loading" begin
        nx, nw, nb = 8, 2, 5
        u = randn(nb, nw) .* 0.1
        v = randn(nb, nw) .* 0.1
        plan = PAINTER.planarray_par(u, v, nx, nw)

        # Empty -> centered Dirac
        yc0, x0 = PAINTER.checkinit([], nb, nx, nw, plan)
        @test size(yc0) == (nb, nw)
        @test size(x0) == (nx, nx, nw)
        @test x0[5, 5, 1] == 1.0

        # 1D: nx*nx, nx*nx*nw, nb*nw
        yc1a, x1a = PAINTER.checkinit(ones(nx * nx), nb, nx, nw, plan)
        @test size(yc1a) == (nb, nw) && size(x1a) == (nx, nx, nw)

        yc1b, x1b = PAINTER.checkinit(ones(nx * nx * nw), nb, nx, nw, plan)
        @test size(yc1b) == (nb, nw) && size(x1b) == (nx, nx, nw)

        yc1c, x1c = PAINTER.checkinit(ones(nb * nw), nb, nx, nw, plan)
        @test size(yc1c) == (nb, nw) && size(x1c) == (nx, nx, nw)

        # 2D: nx x nx, nx^2 x nw, nb x nw
        yc2a, x2a = PAINTER.checkinit(ones(nx, nx), nb, nx, nw, plan)
        @test size(yc2a) == (nb, nw) && size(x2a) == (nx, nx, nw)

        yc2b, x2b = PAINTER.checkinit(ones(nx * nx, nw), nb, nx, nw, plan)
        @test size(yc2b) == (nb, nw) && size(x2b) == (nx, nx, nw)

        yc2c, x2c = PAINTER.checkinit(ones(nb, nw), nb, nx, nw, plan)
        @test size(yc2c) == (nb, nw) && size(x2c) == (nx, nx, nw)

        # 3D: nx x nx x nw
        yc3, x3 = PAINTER.checkinit(ones(nx, nx, nw), nb, nx, nw, plan)
        @test size(yc3) == (nb, nw) && size(x3) == (nx, nx, nw)

        # String path to FITS file
        mktempdir() do tmpdir
            fpath = joinpath(tmpdir, "xinit.fits")
            FITS(fpath, "w") do f
                write(f, ones(Float64, nx, nx, nw))
            end
            ycf, xf = PAINTER.checkinit(fpath, nb, nx, nw, plan)
            @test size(ycf) == (nb, nw)
            @test size(xf) == (nx, nx, nw)
        end
    end

    @testset "painterinit validation & default fallbacks" begin
        wvlt = [WT.db1, WT.haar]
        oi = PAINTER.painterinputinit()

        # Negative and non-integer values trigger default fallbacks
        oi = PAINTER.painterinit(
            oi, "nonexistent_folder_xyz_12345", -10.5,
            -1.0, -1.0, -1.0, -1.0,
            -1.0, -1.0, -1.0, -1.0, -1.0, -1.0,
            -1.0, -1.0, -1.0, -1.0, -0.5,
            ones(Float64, 8, 8), ones(Float64, 8, 8), wvlt,
            "unknown_dptype", -2.5, 1:5, PAINTER.painterplotfct; gpu=false
        )
        @test oi.FOV == 0.04
        @test oi.nx == 64
        @test oi.lambda_spat == 1e-3
        @test oi.lambda_spec == 1e-3
        @test oi.lambda_L1 == 1e-3
        @test oi.epsilon == 1e-6
        @test oi.rho_y == 10.0
        @test oi.rho_spat == 1.0
        @test oi.rho_spec == 4.0
        @test oi.rho_ps == 0.5
        @test oi.alpha == 1.0
        @test oi.beta == 1.0
        @test oi.eps1 == 1e-4
        @test oi.eps2 == 1e-4
        @test oi.dptype == "all"
        @test oi.dpprm == 1
        @test isdir(oi.Folder)

        # 3D mask3D & xinit3D + FITS paths
        mktempdir() do tmpdir
            mpath = joinpath(tmpdir, "mask.fits")
            xpath = joinpath(tmpdir, "xinit.fits")
            FITS(mpath, "w") do f; write(f, ones(Float64, 8, 8)); end
            FITS(xpath, "w") do f; write(f, ones(Float64, 8, 8, 2)); end

            oi2 = PAINTER.painterinputinit()
            oi2 = PAINTER.painterinit(
                oi2, "", 8, 1e-3, 1e-3, 1e-3, 1e-6,
                10.0, 10.0, 10.0, 1.0, 1.0, 1.0,
                1.0, 1.0, 1e-4, 1e-4, 0.04,
                mpath, xpath, wvlt, "all", 1, 1:2, PAINTER.painterplotfct
            )
            @test size(oi2.mask3D) == (8, 8)
            @test size(oi2.xinit3D) == (8, 8, 2)

            oi3 = PAINTER.painterinputinit()
            oi3 = PAINTER.painterinit(
                oi3, tmpdir, 8, 1e-3, 1e-3, 1e-3, 1e-6,
                10.0, 10.0, 10.0, 1.0, 1.0, 1.0,
                1.0, 1.0, 1e-4, 1e-4, 0.04,
                ones(Float64, 8, 8, 2), ones(Float64, 8, 8, 2), wvlt,
                "ref", 2, 1:2, PAINTER.painterplotfct
            )
            @test size(oi3.mask3D) == (8, 8, 2)
            @test oi3.dptype == "ref"
            @test oi3.dpprm == 2
        end

        # Error branches
        @test_throws ErrorException PAINTER.painterinit(
            PAINTER.painterinputinit(), "", 8, 1e-3, 1e-3, 1e-3, 1e-6,
            10.0, 10.0, 10.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1e-4, 1e-4, 0.04,
            [], [], wvlt, 123, 1, 1:2, PAINTER.painterplotfct
        )
        @test_throws ErrorException PAINTER.painterinit(
            PAINTER.painterinputinit(), 123, 8, 1e-3, 1e-3, 1e-3, 1e-6,
            10.0, 10.0, 10.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1e-4, 1e-4, 0.04,
            [], [], wvlt, "all", 1, 1:2, PAINTER.painterplotfct
        )
        @test_throws ErrorException PAINTER.painterinit(
            PAINTER.painterinputinit(), "", 8, 1e-3, 1e-3, 1e-3, 1e-6,
            10.0, 10.0, 10.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1e-4, 1e-4, 0.04,
            [], [], ["not_a_wavelet"], "all", 1, 1:2, PAINTER.painterplotfct
        )
        @test_throws ErrorException PAINTER.painterinit(
            PAINTER.painterinputinit(), "", 8, 1e-3, 1e-3, 1e-3, 1e-6,
            10.0, 10.0, 10.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1e-4, 1e-4, 0.04,
            [], [], wvlt, "all", 1, 1:2, "not_a_function"
        )
    end
end
