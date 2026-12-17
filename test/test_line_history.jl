using Test, Titan
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/line_history.jl")

@testset "H₂ history proposals" begin
    tables=Experiment.H2Inputs.load(only(ARGS))
    field(b,j,r,p)=H2MaterialField(tables,fill(b,1,3),fill(j,1,3),fill(0.75,3),
                                    fill(r,3),fill(r*p,3))
    f=field(.2,1.,1.,2.)
    p=field(.4,2.,2.,3.)
    q=field(.9,6.,4.,7.)
    x,y,z=[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]
    # Equal weights are optimal for the three orthogonal unit defects.
    past=[(p,y),(q,z)]
    a=accelerated(f,x,past)
    @test a.β ≈ fill(.5,1,3)
    @test a.J ≈ fill(3.,1,3)
    @test a.absorbed ≈ fill(4.,3)
    @test a.ρ===f.ρ && a.ortho===f.ortho
    @test all(==(.2),f.β) && all(==(6.),q.J)
    @test accelerated(f,x,[(p,y),(q,y)])===nothing
    # The exact zero-defect extrapolation 2f-q has negative coefficients.
    @test accelerated(f,x,[(q,2x),(p,x+y)])===nothing
    @test history_field!(copy(past),3,f,x,false,2)[2]==:anderson
    @test history_field!(copy(past),3,f,x,true,2)==(f,:fresh)
    @test history_field!(copy(past),3,f,x,false,1)==(f,:fresh)
    @test history_field!([(p,y),(q,y)],2,f,x,false,2)[2]==:secant
    onlyone=[(p,y)]
    @test history_field!(onlyone,1,f,x,false,2)[2]==:secant
    @test onlyone==[(f,x)]
end
