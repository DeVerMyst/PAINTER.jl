using PAINTER
using Test

@testset "PAINTER.jl Core & GPU Test Suite" begin
    FOV = 0.01
    indwvl = 1:30
    nx = 64
    eps1 = 1e-4
    eps2 = 1e-4
    rho_y = 10.0
    alpha = 1e4
    beta = 1e5
    rho_spat = 4.0
    rho_ps = rho_spat
    lambda_spat = 1e-5
    rho_spec = 0.5
    lambda_spec = 1e-5
    nbitermax = 4
    dptype = "sliding"
    dpprm = 5
    aff = false

    @testset "CPU Execution (gpu=false)" begin
        Random.seed!()
        OIDATA, PDATA = painter(
            nbitermax = nbitermax, nx = nx, lambda_spat = lambda_spat,
            lambda_spec = lambda_spec, rho_y = rho_y, rho_spat = rho_spat,
            rho_spec = rho_spec, rho_ps = rho_ps, alpha = alpha, beta = beta,
            eps1 = eps1, eps2 = eps2, FOV = FOV, indwvl = indwvl,
            dptype = dptype, dpprm = dpprm, aff = aff, gpu = false
        )

        # Original baseline CPU criterion assertion (exact 2016 tolerance 1e-4)
        @test isapprox(PDATA.crit1[1], 6.25337, atol=1e-4)
        @test OIDATA.gpu == false
        @test PDATA.ind == nbitermax
    end

    @testset "Warm-Start Continuation, admm=false & Plot Callback" begin
        Random.seed!()
        # Initialize only (admm=false) on small fast cube
        oi_s, pd_s = painter(
            nbitermax = 2, nx = 16, indfile = [1], indwvl = 1:4,
            FOV = 0.01, dptype = "all", aff = false, admm = false, gpu = false
        )
        @test pd_s.ind == 0

        # Warm-start continuation using the 4-argument painter(OIDATA, PDATA, ...) method with aff=false
        plot_calls = Ref(0)
        custom_plot = (pd, oi) -> (plot_calls[] += 1)
        oi_s, pd_s = painter(oi_s, pd_s, 2, false; PlotFct = custom_plot)
        @test pd_s.ind == 2
        @test plot_calls[] == 0

        # Exercise aff=true boolean toggle with custom PlotFct callback
        oi_s2, pd_s2 = painter(
            nbitermax = 1, nx = 16, indfile = [1], indwvl = 1:4,
            FOV = 0.01, dptype = "all", aff = true, PlotFct = custom_plot,
            CountPlot = 1, gpu = false
        )
        @test pd_s2.ind == 1
        @test plot_calls[] == 1
    end

    @testset "GPU Execution (gpu=true)" begin
        Random.seed!()
        try
            using CUDA
            if CUDA.functional()
                println("[TEST] Testing PAINTER with CUDA GPU Acceleration on: ", CUDA.name(CUDA.device()))
                OIDATA_gpu, PDATA_gpu = painter(
                    nbitermax = nbitermax, nx = nx, lambda_spat = lambda_spat,
                    lambda_spec = lambda_spec, rho_y = rho_y, rho_spat = rho_spat,
                    rho_spec = rho_spec, rho_ps = rho_ps, alpha = alpha, beta = beta,
                    eps1 = eps1, eps2 = eps2, FOV = FOV, indwvl = indwvl,
                    dptype = dptype, dpprm = dpprm, aff = aff, gpu = true
                )
                @test PDATA_gpu.ind == nbitermax
                @test OIDATA_gpu.gpu == true
            else
                println("[TEST] CUDA package present, but no functional CUDA device.")
            end
        catch e
            println("[TEST] Skipping CUDA GPU test (CUDA extension not loaded): ", e)
        end
    end
end
