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
