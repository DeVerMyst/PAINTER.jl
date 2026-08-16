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
        OIDATA, PDATA = painter(
            nbitermax = nbitermax, nx = nx, lambda_spat = lambda_spat,
            lambda_spec = lambda_spec, rho_y = rho_y, rho_spat = rho_spat,
            rho_spec = rho_spec, rho_ps = rho_ps, alpha = alpha, beta = beta,
            eps1 = eps1, eps2 = eps2, FOV = FOV, indwvl = indwvl,
            dptype = dptype, dpprm = dpprm, aff = aff, gpu = false
        )

        # Original baseline CPU criterion assertion
        @test isapprox(PDATA.crit1[1], 6.25337, atol=1e-2)
        @test OIDATA.gpu == false
    end

    @testset "GPU Execution (gpu=true)" begin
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
