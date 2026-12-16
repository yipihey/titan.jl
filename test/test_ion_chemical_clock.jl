using Test
include("ion_chemical_clock.jl")

@testset "Cloud composition coordinates" begin
    a=origin_seed(ARGS[1],ARGS[2])
    model=CloudClock(a.base,a.base.mass)
    old=a.balanced
    # Exercise each diagnostic on a synthetic perturbation only.
    # Neither synthetic state is passed to a solver or written to disk.
    function probe(k,fields)
        gas=copy(old.gas)
        gas[k]=merge(gas[k],fields)
        IonClock.changes(model,old,merge(old,(;gas)),1.)
    end
    for k in (1,83,100)
        s=old.gas[k]
        @test chemical_fractions(merge(s,(z=2*s.z,rho=2*s.rho)))==chemical_fractions(s)
        for (kind,key) in ((:electrons,:ne),(:molecules,:nH2),(:hd,:nHD))
            j=only(findall(==(key),TR.SPECIES))
            next=kind==:hd ? s.z[j]+.03*s.totals[2]*s.rho : s.z[j]*exp(-.03)
            result=probe(k,(z=Base.setindex(s.z,next,j),))
            @test (result.kind,result.zone)==(kind,k)
            @test result.peak≈0.03
        end
        hot=probe(k,(T=2*s.T,))
        @test (hot.kind,hot.zone)==(:temperature,k)
        @test hot.peak≈log(2.)
    end
    # A different limit cannot reuse the measured rate from this history.
    mktempdir() do tmp
        path=joinpath(tmp,"changed")
        @test_throws "Different experiment" chemistry_run(ARGS[1],ARGS[2],path,.02,
            6.862200687678322e11,joinpath(ARGS[3],"c10","step-59","checkpoint"))
        @test !ispath(path)
    end
end
