using Test
include("../scripts/cloud_finite.jl")

@testset "Isobaric chemistry history" begin
    # A single reaction with a known equilibrium forcing. Include a
    # stiff mode that equilibrates many orders faster than the interval.
    for z in BigFloat.((0.,1.e-10,1.,10.,1.e18))
        m = advance_matrix(reshape([-z],1,1),BigFloat[1],big"1.0")
        f = iszero(z) ? big"1.0" : -expm1(-z)/z
        r = iszero(z) ? big"0.5" : (1-f)/z
        @test isapprox(m.constant[1],f;rtol=1.e-28)
        @test isapprox(m.ramp[1],r;rtol=1.e-28)
        @test isapprox(m.prop[1],exp(-z);atol=1.e-28)
    end

    # Exact integration of a linearly varying drive b=2+t over [0,3].
    # Midpoint interpolation is exact for constant forcing. The ramp
    # quadrature has a factor of four reduction with each doubling.
    drive(t) = (;J=zeros(BigFloat,1,1),b=BigFloat[2+t])
    start = (;constant=BigFloat[0],ramp=BigFloat[0])
    for n in (1,2,4)
        a = interval(drive(0),drive(1),0.,1.,start,n)
        b = interval(drive(1),drive(3),1.,3.,a,n)
        @test b.constant[1] ≈ 10.5
        @test (6-b.ramp[1])*n^2 ≈ 0.25
    end
    @test_throws ErrorException interval(drive(1),drive(1),1.,1.,start,1)

    # Ideal gas of fixed molecular weight. The rate depends on density
    # and temperature. At fixed pressure d ln rho = -d ln T.
    d = (ρ=2.,T=4.,p=24.,dp=[12.,6.,0.],du=[0.,4.5,7.],
         dS=reshape([2.,3.,-5.],1,3))
    g = gas_tangent(d)
    @test g.cp0==7.5
    @test g.delta0==1
    @test g.J[1,1]==-5
    @test g.b==[8.]
    @test g.h==[1.75]
    @test g.expansion==[0.]

    # Two unequal coupled reaction times and a conserved total fraction.
    J = BigFloat[-2 3; 2 -3]
    b = BigFloat[4,-4]
    for dt in (big"1.0",big"1e14")
        m = advance_matrix(J,b,dt)
        @test abs(sum(m.constant)) < 1e-26
        @test abs(sum(m.ramp)) < 1e-26
        @test isapprox(m.constant[1],-big"0.8"*expm1(-5dt);rtol=1e-26)
    end
end
