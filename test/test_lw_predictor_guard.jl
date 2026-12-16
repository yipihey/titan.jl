# Use exact binary scales to exercise both sign cancellation and the
# conversion of force density into an impulse on a staggered face.
using Test
using Titan.Constants: C_LIGHT
include("../scripts/lw_predictor_guard.jl")

@testset "Frozen energy, gas response and staggered impulse" begin
    # Two groups, three shells. Outer and inner velocities are fixed.
    function sample()
        (;kap_E=zeros(2,3),Eθ=ones(2,3),emiss=zeros(2,3),
          Λ_line=zeros(2,3),dθ=[1.,2.,4.],chi_mom=ones(2,4),Fθ=zeros(2,4),
          dmθ=[2.,6.,10.],csθ=[2.,4.,8.])
    end
    w=sample()
    L=(neqn=3,iu=2)
    rows=zeros(12)
    a=guard_exchange(w,rows,L,3)
    # Equal absorption and emission cancel in the gas source. Their
    # changes must remain visible even with a vanishing total row.
    w.kap_E[1,1]=1.
    w.emiss[1,1]=C_LIGHT
    w.Λ_line[2,2]=16.
    w.Fθ[1,:].=C_LIGHT .* [1e6,2.,4.,1e6]
    w.Fθ[2,:].=-w.Fθ[1,:]
    w.csθ[3]=1.
    rows[5]=8.
    rows[8]=-16.
    b=guard_exchange(w,rows,L,3)
    changes=guard_changes(a,b,zeros(3),[0.,-12.,5.],2.)
    @test changes.energy==[C_LIGHT,1.,0.]
    @test changes.matter==[0.,0.25,1.]
    @test changes.impulse==[4.,16.]
    @test changes.motion==[2.,4.]
    same=guard_changes(a,a,zeros(3),zeros(3),2.)
    @test all(iszero,same)
    @test a.cs==[2.,4.,8.]
    @test all(iszero,a.force)
    b.dm[1]=3.
    @test_throws AssertionError guard_changes(a,b,zeros(3),zeros(3),2.)
end
