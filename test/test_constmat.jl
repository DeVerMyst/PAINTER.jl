@testset "Constant Matrices & Operators (painterconstmat)" begin
    @testset "Differential Phase Matrices (all modes)" begin
        closure = [1 2 3]
        nb, nw = 3, 7

        # T3 only (DP = 0)
        HT3 = PAINTER.phasetophasediff(closure, nw, nb, 1, 0, "all", 1)
        @test size(HT3) == (nw, nb * nw)

        # DP only (T3 = 0) for every dptype
        H_all = PAINTER.phasetophasediff(closure, nw, nb, 0, 1, "all", 1)
        @test size(H_all) == (nb * (nw - 1), nb * nw)

        H_ref = PAINTER.phasetophasediff(closure, nw, nb, 0, 1, "ref", 3)
        @test size(H_ref) == (nb * (nw - 1), nb * nw)

        H_diag = PAINTER.phasetophasediff(closure, nw, nb, 0, 1, "diag", 1)
        @test size(H_diag) == (nb * (nw - 1), nb * nw)

        # framedp with remainder (nw=7, horiz=3 -> 2 blocks of 3 + remainder 1? Wait: horiz2 = (7-6)-1=0; use nw=8, horiz=3 -> horiz2=1 > 0)
        H_frame_rem = PAINTER.phasetophasediff(closure, 8, nb, 0, 1, "frame", 3)
        @test size(H_frame_rem, 2) == nb * 8

        H_frame_exact = PAINTER.phasetophasediff(closure, 6, nb, 0, 1, "frame", 3)
        @test size(H_frame_exact, 2) == nb * 6

        H_sliding = PAINTER.phasetophasediff(closure, nw, nb, 0, 1, "sliding", 3)
        @test size(H_sliding) == (nb * (nw - 1), nb * nw)

        H_phase = PAINTER.phasetophasediff(closure, nw, nb, 0, 1, "phase", 1)
        @test size(H_phase) == (nb * nw, nb * nw)
        @test H_phase == sparse(I, nb * nw, nb * nw)

        # Combined T3 + DP
        H_both = PAINTER.phasetophasediff(closure, nw, nb, 1, 1, "all", 1)
        @test size(H_both) == (nw + nb * (nw - 1), nb * nw)

        # Invalid dptype error
        @test_throws ErrorException PAINTER.phasetophasediff(closure, nw, nb, 0, 1, "invalid_mode", 1)
    end

    @testset "Von Mises Kappa estimation (ItKappa)" begin
        K_in = [0.05, 0.2, 1.0]
        k_est = PAINTER.ItKappa(K_in)
        @test length(k_est) == length(K_in)
        @test all(k_est .>= 0.0)
        # Smaller phase error -> larger concentration parameter kappa
        @test k_est[1] > k_est[2] > k_est[3]
    end

    @testset "NUFFT Plans, NUDFT 3D & Matrix Inversion" begin
        nb, nx, nw = 4, 8, 2
        u = [0.1 0.2; -0.3 0.1; 0.05 -0.15; 0.25 -0.2]
        v = [-0.1 0.15; 0.2 -0.25; 0.1 0.05; -0.2 0.1]

        plans = PAINTER.planarray_par(u, v, nx, nw)
        @test length(plans) == nw

        # Out-of-bounds nodes should be clamped cleanly by toplan
        u_oob = fill(100.0, nb, nw)
        v_oob = fill(-100.0, nb, nw)
        plans_oob = PAINTER.planarray_par(u_oob, v_oob, nx, nw)
        @test length(plans_oob) == nw

        F3D = PAINTER.nudft3d_par(u, v, nb, nx, nw)
        @test length(F3D) == nw
        @test size(F3D[1]) == (nb, nx * nx)

        M = PAINTER.invmat_par(F3D, 10.0, 5.0, nw)
        @test length(M) == nw
        @test size(M[1]) == (nb, nb)
        # Check inverse accuracy
        A1 = (10.0 / 5.0) * F3D[1] * F3D[1]' + I
        @test isapprox(M[1] * A1, Matrix(I, nb, nb), atol=1e-10)

        # Error branches of nudft3d_par
        @test_throws ErrorException PAINTER.nudft3d_par(u, v, nb, 0, nw)
        @test_throws ErrorException PAINTER.nudft3d_par(zeros(4, 2), zeros(2, 4), nb, nx, nw)
        @test_throws ErrorException PAINTER.nudft3d_par(zeros(4, 2), zeros(3, 2), nb, nx, nw)
    end
end
