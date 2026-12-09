@testset "OIFITS Reading & Closure Clusters (painteroifits)" begin
    @testset "spatialfrequencies & diffphi helpers" begin
        u_coord = [10.0, 20.0, 30.0]
        v_coord = [5.0, -5.0, 15.0]
        wvl = [1.5e-6, 2.0e-6]
        U, V = PAINTER.spatialfrequencies(u_coord, v_coord, wvl)
        @test size(U) == (3, 2)
        @test size(V) == (3, 2)
        @test isapprox(U[1, 1], 10.0 / 1.5e-6)
        @test isapprox(V[2, 2], -5.0 / 2.0e-6)

        HDP = PAINTER.alldp(3, 2)
        dp = [0.1 0.2; 0.3 0.4; 0.5 0.6]
        dperr = fill(0.01, 3, 2)
        @test length(PAINTER.diffphi(dp, HDP)) == 3
        @test all(PAINTER.diffphierr(dperr, HDP) .>= 0.0)
    end

    @testset "Closure clustering (connected & disconnected triangles)" begin
        # Two connected triangles sharing base 2, plus one disconnected triangle (5,6,7)
        closure = [1 2 3; 2 4 8; 5 6 7]
        clusters = PAINTER.independentT3(closure)
        @test length(clusters) == 2

        baseNb = PAINTER.basesincluster(clusters)
        @test length(baseNb) == 2

        ordered = PAINTER.makeclusterordered(clusters, baseNb)
        @test length(ordered) == 2

        rows = PAINTER.t3row(closure, clusters)
        @test sort(vcat(rows[1], rows[2])) == [1, 2, 3]
    end

    @testset "readoifits on real datasets & edge cases" begin
        # Empty folder -> error
        mktempdir() do tmpdir
            oi_empty = PAINTER.painterinputinit()
            oi_empty.Folder = tmpdir
            @test_throws ErrorException PAINTER.readoifits(oi_empty)
        end

        # Default OIFITS folder: subset of files, all wavelengths (indwvl=[])
        oifits_dir = joinpath(dirname(pathof(PAINTER)), "OIFITS")
        oi = PAINTER.painterinputinit()
        oi.Folder = oifits_dir
        oi.dptype = "all"
        oi.dpprm = 1
        oi = PAINTER.readoifits(oi, [1], [])
        @test oi.nb > 0
        @test oi.nw > 0
        @test oi.isDP == 1
        @test length(oi.indfile) == 1

        # Single wavelength -> isDP == 0 (closure phases only)
        oi_1w = PAINTER.painterinputinit()
        oi_1w.Folder = oifits_dir
        oi_1w.dptype = "all"
        oi_1w.dpprm = 1
        oi_1w = PAINTER.readoifits(oi_1w, [1], [1])
        @test oi_1w.nw == 1
        @test oi_1w.isDP == 0

        # BC04 dataset (no OI_VIS table -> triggers missing OI_VIS fallback)
        bc04_dir = joinpath(dirname(pathof(PAINTER)), "demo", "OIFITS_bc04")
        if isdir(bc04_dir)
            oi_bc = PAINTER.painterinputinit()
            oi_bc.Folder = bc04_dir
            oi_bc.dptype = "all"
            oi_bc.dpprm = 1
            oi_bc = PAINTER.readoifits(oi_bc, [], [])
            @test oi_bc.nb > 0
            @test oi_bc.nw >= 1
        end
    end
end
