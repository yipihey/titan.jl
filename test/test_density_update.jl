module DensityUpdateTests

using Test, Titan, ForwardDiff
using Titan.Residuals: _density_update, compute_scales, apply_update!, build_old_stage,
                       residual!, EqLayout, BoundarySpec

@testset "Round the density increment only once" begin
    up = 0.49eps()
    @test exp(up)==1.
    @test _density_update(1.75,up)==nextfloat(1.75)
    down = -0.26eps()
    @test 1.25*exp(down)<1.25
    @test _density_update(1.25,down)==1.25
    @test expm1(-48.) == -1.
    @test _density_update(1.,-48.)==exp(-48.)>0
    setprecision(BigFloat,256) do
        for rho in (1.75,1.8e-25,1e-3,1e8), d in (0.,up,down,-up,-down,0.3,
                -0.3,log(2.),-log(2.),nextfloat(log(2.)),prevfloat(-log(2.)),-48.,48.)
            x = _density_update(rho,d)
            expected = BigFloat(rho)*exp(BigFloat(d))
            # Allow rounding of the transcendental and the final product.
            @test abs(x-expected) <= 2eps(x)
            @test ForwardDiff.derivative(h->_density_update(rho,h),d)==x
            @test ForwardDiff.value(_density_update(rho,ForwardDiff.Dual(d,1.)))==x
        end
    end
end

@testset "Line search and accepted density agree" begin
    cfg = TitanConfig(radiation=RadiationConfig(enabled=false),
        microphysics=MicrophysicsConfig(eos=:ideal,kinetics=:none,
            include_deuterium=false,include_nucnet=false,include_neutrinos=false),
        convection=ConvectionConfig(enabled=false))
    st = SimState(8,cfg)
    st.r .= (0:8).*1.0e10
    st.rho .= 1.75
    st.T .= 1000.
    old = build_old_stage(st,cfg)
    st.m[2:end] .= cumsum(old.dm)
    old = build_old_stage(st,cfg)
    L,bc = EqLayout(cfg),BoundarySpec()
    sc = compute_scales(st,cfg;dt=1.)
    d = zeros(L.neqn*(st.nz+1))
    k = 4
    j = (k-1)*L.neqn+L.id
    d[j] = 0.98eps()
    accepted = copy(st)
    apply_update!(accepted,d,sc,L;α=0.5)
    @test accepted.rho[k]==nextfloat(st.rho[k])
    trial,actual = similar(d),similar(d)
    residual!(trial,d./2,st,old,sc,cfg,bc,L,1.,1.)
    residual!(actual,zero(d),accepted,old,sc,cfg,bc,L,1.,1.)
    @test trial[j]==actual[j]==eps(st.rho[k])*old.dV[k]
end

end
