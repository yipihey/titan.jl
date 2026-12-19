using Test, Titan, ForwardDiff
using Titan.TDC: tdc_dmix
@testset "Turbulent transport coefficients" begin
    cfg = Titan.Config.TitanConfig(
        mesh=Titan.Config.MeshConfig(geometry=:planar,regular_centre=false),
        convection=Titan.Config.ConvectionConfig(enabled=true,alpha_t=0.37,alpha_d=1.5))
    par = Titan.TDC._tdc_par(cfg)
    @test par.α_t == 0.37
    @test par.α_D == 1.5
    @test par.α_p == 2/3
    @test par.A_s == par.A_c == par.A_d == 1
    # Check the prior implementation and its exact AD tangent on both
    # sides of the onset, including negative line-search trial velocities.
    ℓ,cs = 7e8,2e5
    a = 1e-5 * cs
    function previous(w)
        v = ForwardDiff.value(w) <= 0 ? zero(w) : (w*w)/sqrt(w*w + (1e-5 * cs)^2)
        (par.α_D/3.0)*ℓ*v
    end
    D(w) = tdc_dmix(w,ℓ,cs,par)
    for w in (-a,0.,eps(a),a/100,a,100a,cs)
        @test D(w) === previous(w)
        @test ForwardDiff.derivative(D,w) === ForwardDiff.derivative(previous,w)
        # Independent derivative of w²/sqrt(w²+a²), normalized by D/w.
        slope = w <= 0 ? 0. : D(w)/w * (1 + a^2/(w^2+a^2))
        @test ForwardDiff.derivative(D,w) ≈ slope rtol=8eps()
    end
    @test D(a) ≈ tdc_dmix(a,ℓ,par)/sqrt(2) rtol=2eps()
    # Standalone backward Euler diffusion between two unit mass cells.
    # Conductance = (1.5/3) * 1 * 2 = 1. After a unit time the
    # concentration difference must shrink by a factor of three.
    st = Titan.State.SimState(2,cfg)
    st.r .= (0.,1.,2.)
    st.rho .= 1.
    st.w .= (0.,2.,0.)
    y = [1. 0.; 0. 1.]
    Titan.Mixing.mix_field!(y,st,ones(3),cfg,1.)
    @test y ≈ [2. 1.; 1. 2.] / 3 rtol=4eps()
end

@testset "Local eddy equilibrium and relaxation with no spatial transport" begin
    # One interior face, unit masses, no advection or turbulent diffusion.
    # These are fixed thermodynamic inputs, independent of the cloud replay.
    tdc = Titan.TDC
    geom = tdc.TDCGeom(2,[0.,1.,2.],ones(2),ones(2),ones(2),zeros(3),zeros(2))
    par = tdc.TDCPar(α_t=0.)
    H,ℓ,g,δ,cp,ρ,T,S = 1e9,1.5e9,1e3,1.2,2e8,1e-6,1e4,0.01
    for τ in (0.,1e-9,1.,1e9)
        a,U = tdc.tdc_ay(ℓ,g,δ,H,cp,ρ,τ/(ρ*ℓ),T)
        back = tdc.TDCBack(fill(a,3),fill(U,3),fill(S,3),fill(ℓ,3),fill(ρ,2),fill(ℓ,2))
        # Ludwig et al. 1999, Appendix A, with Titan's f3=24 and f4=3.
        # B = w/Γ expressed without a reciprocal optical depth at τ=0.
        B = 24*Titan.Constants.SIGMA_SB*T^3*τ/(ρ*cp*(τ^2+3))
        drive = (g*δ*ℓ^2/(8H))*S
        v = 2drive/(sqrt(B^2+4drive)+B)
        # Roundoff in the velocity and flux includes the operations in
        # tdc_ay. Scale flux error by the gross driving term before loss.
        @test tdc.tdc_mlt_w(a,U,S) ≈ v rtol=32eps()
        gross = ρ*cp*T*v*ℓ/(2H)*S
        @test abs(tdc.tdc_flux(v,a,U,S,ℓ,ρ,cp,T,H,par) - gross*v/(v+B)) <= 32eps()*gross

        # dw/dt = (drive-Bw-w²)/ℓ. Over one relaxation time the ratio
        # (w-v)/(w+v+B) falls by e. Backward Euler approaches the exact
        # value from the initial side, for growth as well as decay.
        relax = ℓ/(2v+B)
        function evolve(start,n)
            old = [0.,start,0.]
            row = similar(old)
            h = relax/(n*ℓ)
            for _ in 1:n
                # The positive backward Euler root solves
                # h w² + (1+hB)w = w_old + h drive.
                rhs = old[2] + h*drive
                linear = 1+h*B
                w = 2rhs/(linear+sqrt(linear^2+4h*rhs))
                tdc.tdc_F!(row,[0.,w,0.],old,geom,back,relax/n,par)
                # The positive and negative terms each sum to rhs.
                @test abs(row[2]) <= 32eps()*rhs
                old[2] = w
            end
            old[2]
        end
        for start in (0.,2v)
            q = (start-v)/(start+v+B)*exp(-1.)
            exact = (v+q*(v+B))/(1-q)
            coarse,fine = evolve(start,1),evolve(start,2)
            @test start < coarse < fine < exact || start > coarse > fine > exact
        end
    end
end
