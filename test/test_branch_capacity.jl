using Test
include("../scripts/branch_capacity.jl")

@testset "Isobaric and adiabatic response at fixed photon weight" begin
    # Ideal monatomic gas, passive tracer. R and cv are per unit mass.
    # The heat capacity follows directly from h = 5 RT/2 + 4 E/(3 rho).
    R,cv = 3.0,4.5
    for rho in (1e-12,1.,1e12), T in (10.,1e4,1e6), wt in (0.,1e-12,0.25,1.)
        p = R*rho*T
        d = (;ρ=rho,T,p,dp=[R*T,R*rho,0.],du=[0.,cv,0.],
             dS=reshape([0.,0.,-1.],1,3))
        g = gas_tangent(d;rad_wt=wt)
        E = wt*A_RAD*T^4
        delta = 1+4E/(3p)
        cV = cv+4E/(rho*T)
        cp = cV+R*delta^2
        gamma = (p/(p+E/3))*(cp/cV)
        # Count the rounded products in the double precision references.
        @test Float64(g.delta0) ≈ delta rtol=16eps()
        @test Float64(g.cp0) ≈ cp rtol=16eps()
        @test Float64(compression_tangent(d;rad_wt=wt).gamma0) ≈ gamma rtol=16eps()
        @test adiabat(d,1.,wt) ≈ gamma rtol=16eps()
        @test first_law_gamma(d,1.,wt) ≈ gamma rtol=16eps()
        @test Comparison54.LinearResponse.lresp(d,1.;rad_wt=wt).gam1 ≈ gamma rtol=16eps()
    end

    # Off equilibrium, let a single reaction alter the energy but
    # leave pressure unchanged. Density drives the reaction, so
    # substituting the equilibrium thermodynamic identity is invalid.
    d = (ρ=2.,T=4.,p=24.,dp=[12.,6.,0.],du=[0.,4.5,7.],
         dS=reshape([2.,3.,-5.],1,3))
    for wt in (0.,1.), omega in (0.,1.,20.)
        ref = adiabat(d,omega,wt)
        c = compression_tangent(d;rad_wt=wt)
        x = (im*BigFloat(omega)*I-c.J) \ c.b
        @test Float64(c.gamma0+dot(c.pressure,real.(x))) ≈ ref rtol=16eps()
        @test first_law_gamma(d,omega,wt) ≈ ref rtol=16eps()
        @test !isapprox(Comparison54.LinearResponse.lresp(d,omega;rad_wt=wt).gam1,ref)
    end
end
