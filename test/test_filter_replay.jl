# Standalone on the research branch with 82ab0736 available locally.
using Titan, Test, SHA
module UpstreamFilter
using SHA
let source = read(`git show 82ab073677c743d33ebe257f56a8bd20f839e64e:src/solver/Trbdf2.jl`,String)
    @assert bytes2hex(sha256(source))=="3481190cfb10922d4cafa51dfa94463de3cd7f145c57dd050691ab1835175963"
    a=first(findfirst("const THETA_NL_TARGET",source))
    b=first(findfirst("@inline function _commit_step!",source))
    Base.include_string(@__MODULE__,source[a:b-1])
end
end

@testset "H211b curvature proposal without contraction input" begin
    for error in (0.,1e-12,0.15,0.81,1.2), prior in (0.,0.4,1.,3.24),
        ratio in (0.,0.05,0.8,1.,1.2,20.), n in 0:1, e in 0:1, rad in (false,true)
        prev=ratio==0 ? 0. : 1/ratio
        ref=UpstreamFilter._h211b_step_factor(error,0.,0.,1.,prev,prior;
                                             nrej_newton=n,nrej_err=e,radiation_retry=rad)
        factor,history=Titan.Trbdf2._filtered_proposal(error,1.,prev,prior,n,e,rad)
        # Upstream evaluates the fourth power and inverse even with zero
        # contraction input. Allow a few roundoff units for that difference.
        @test isapprox(factor,ref.fac;rtol=8eps())
        @test isapprox(history,ref.err_state;rtol=8eps())
        @test 0.35<=factor<=1.85
        (n>0 || e>0) && @test factor<=1.
    end
end
