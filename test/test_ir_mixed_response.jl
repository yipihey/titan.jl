using Test, ForwardDiff
include("../scripts/ir_mixed_response.jl")

@testset "Energy carried by the mixed face power" begin
    for t in (0.,1e-12,0.499,0.5,1.,10.,1e3,1e6),
            start in (-1.,0.,0.5), forcing in (-2.,0.,1.)
        # Recover the terminal correction from the implicit row alone.
        f(x)=ir_difference_row(t,start,x,forcing)
        slope=ForwardDiff.derivative(f,0.)
        @test slope>=1
        finish=-f(0.)/slope
        avg=ir_difference_mean(t,start,finish)
        exact,lastmean=setprecision(256) do
            z,s,q=BigFloat.((t,start,forcing))
            t==0 && return (s+q,s+q/2)
            c=s-q/z
            c*exp(-z)+q/z,c*(-expm1(-z))/z+q/z
        end
        # Cancellation of incident and absorbed energy costs absolute
        # precision on the scale of the two terms in the local ledger.
        tol=32eps()*(abs(start)+abs(forcing))
        @test abs(f(finish))<=tol
        @test abs(finish-exact)<=tol
        @test abs(avg-lastmean)<=tol
        @test abs(t*(avg-lastmean))<=tol
        @test ir_difference_mean(t,start,start)≈start rtol=8eps()
    end
    @test ForwardDiff.derivative(t->ir_difference_mean(t,1.,4.),0.)≈0.25
    @test_throws DomainError ir_difference_mean(-1.,1.,1.)
end

if !isempty(ARGS)
    @testset "Frozen mixed shells" begin
        lines=readlines(only(ARGS))
        @test length(lines)==4
        header=split(first(lines),',')
        for (k,line) in enumerate(lines[2:end])
            d=Dict(zip(header,parse.(Float64,split(line,','))))
            @test (d["step"],d["stage"],d["zone"])==(231,2,k+27)
            t,F=d["tau"],d["raw"]
            f(x)=ir_difference_row(t,0.,x,F)
            last=-f(0.)/ForwardDiff.derivative(f,0.)
            avg=ir_difference_mean(t,0.,last)
            @test last≈d["endpoint"] rtol=16eps()
            @test avg≈d["mean"] rtol=16eps()
            @test abs(last+t*avg-F)<=16eps()*abs(F)
        end
    end
end
