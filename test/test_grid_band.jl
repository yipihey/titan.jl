using Test, Titan

@testset "Nested logarithmic shells" begin
    opts = (;core_cells=4, refine_log=(35,4), inner_rsun=0.02316917068133499,
            cloud_msun=20000., support_msun=72.48364088190752)
    base = Titan.ABN02.production(:z19; nz=209,opts...)
    for (lo,hi,n) in ((117,140,2), (117,140,4), (5,5,2), (209,209,3))
        extra = (hi-lo+1)*(n-1)
        trial = Titan.ABN02.production(:z19; nz=209+extra,opts...,refine_band=(lo,hi,n))
        a,b = base.st,trial.st
        keep = [1:lo-1; lo:n:hi+extra+1; hi+extra+2:b.nz+1]
        @test a.r == b.r[keep]
        @test a.r[1] == a.m[1] == b.m[1] == 0.
        @test all(>(0.),diff(b.r)) && all(>(0.),diff(b.m))
        @test a.m[end] == b.m[end]
        @test trial.cfg == base.cfg
        for i in lo:hi
            j = lo+(i-lo)*n
            @test all(x->isapprox(x,log(a.r[i+1]/a.r[i])/n; atol=8eps()),diff(log.(b.r[j:j+n] ./ b.r[j])))
        end
    end
    for band in ((1,4,2),(3,2,2),(2,4,1),(3,11,2))
        @test_throws ArgumentError Titan.ABN02.production(:z19;nz=12,refine_band=band)
    end
    @test_throws ArgumentError Titan.ABN02.production(:z19;nz=12,refine_log=(5,2),refine_band=(3,5,2))
    @test_throws ArgumentError Titan.ABN02.production(:z19;spacing=:sinh,refine_band=(2,5,2))
    @test_throws ArgumentError Titan.ABN02.production(:abn02;refine_band=(2,5,2))
end
