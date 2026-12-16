# The inner join is the only geometric change. The first eight cells
# keep their inventories and energy, but columns can affect the EOS.
include("ion_mesh.jl")
using Test

@testset "Dyadic inner transition" begin
    @test split_counts(100,FRONT_BAND,8,true)==[ones(Int,8);2;4;fill(8,15);ones(Int,75)]
    @test split_counts(100,FRONT_BAND,8,false)==[ones(Int,10);fill(8,15);ones(Int,75)]
    @test_throws ArgumentError split_counts(100,FRONT_BAND,3,true)
    @test_throws ArgumentError split_counts(100,2:10,4,true)
    @test_throws ErrorException split_counts(100,1:10,4,true)
    base,initial,_,_=clock_seed(ARGS[1],ARGS[2],ARGS[3],260)
    plain,a=subdivide(base,initial,8,true)
    graded,b=subdivide(base,initial,8,:graded)
    @test length(graded.mass)==209
    @test b.r[1]==b.u[1]==0.
    @test all(>(0),diff(b.r))
    @test all(>(0),graded.mass)
    @test plain.mass[1:8]==graded.mass[1:8]
    @test plain.mass[11:end]==graded.mass[15:end]
    @test a.gas[11:end]==b.gas[15:end]
    @test a.E[:,11:end]==b.E[:,15:end]
    @test a.ir_lo[11:end]==b.ir_lo[15:end]
    for field in (:r,:u)
        x,y=getproperty(a,field),getproperty(b,field)
        @test x[1:9]==y[1:9]
        @test x[11:end]==y[15:end]
    end
    @test a.F[:,11:end]==b.F[:,15:end]
    for (i,idx) in ((9,9:10),(10,11:14))
        @test sum(graded.mass[idx])≈plain.mass[i] rtol=64eps()
        @test sum(graded.mass[j]*b.gas[j].energy for j in idx)≈plain.mass[i]*a.gas[i].energy rtol=64eps()
    end
    mktempdir() do tmp
        save_initial(joinpath(tmp,"plain"),plain,a)
        for file in ("start.csv","bath.csv")
            @test read(joinpath(tmp,"plain",file))==read(joinpath(ARGS[4],"step-1",file))
        end
    end
end
