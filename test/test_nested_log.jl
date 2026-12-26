module NestedLogTests
using Test, Titan

@testset "Matched logarithmic grids from the origin" begin
    base = Titan.ABN02.production(:z19;nz=101).st
    half = Titan.ABN02.production(:z19;nz=137,core_cells=2,bisect_log=35).st
    @test isequal(half,Titan.ABN02.production(:z19;nz=137,core_cells=2,refine_log=(35,2)).st)
    for p in (3,4)
        trial = Titan.ABN02.production(:z19;nz=101+36*(p-1),core_cells=p,refine_log=(35,p)).st
        faces = [1+i+min(i,36)*(p-1) for i in 0:101]
        for field in (:r,:m,:u)
            @test getproperty(trial,field)[faces]==getproperty(base,field)
        end
        @test trial.r[1:p+1] ≈ base.r[2].*(0:p)./p
        @test all(diff(trial.r).>0)
        @test all(diff(trial.m).>0)
        @test trial.T[36p+1:end]==base.T[37:end]
        if p==4
            @test trial.r[[1+i+min(i,72) for i in 0:137]]==half.r
        end
    end
    for spec in ((0,4),(1,1),(-1,2),(26,4),(1,typemax(Int)))
        @test_throws ArgumentError Titan.ABN02.production(:z19;nz=101,refine_log=spec)
    end
    @test_throws ArgumentError Titan.ABN02.production(:z19;bisect_log=1,refine_log=(1,4))
    @test_throws ArgumentError Titan.ABN02.production(:z19;spacing=:sinh,refine_log=(1,4))
    @test_throws ArgumentError Titan.ABN02.production(:abn02;refine_log=(1,4))
end
end
