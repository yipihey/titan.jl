module CentralTransport
using Test, Titan, ForwardDiff

# The two fixed walls give no boundary power. The last zone turns the
# flow back to zero, outside the stencil of the central faces reported.
function sample(n,sign)
    cfg = TitanConfig(
        mesh=MeshConfig(geometry=:spherical,mode=:eulerian,regular_centre=true),
        hydro=HydroConfig(gravity=:none,cq1=0.,cq2=0.),
        radiation=RadiationConfig(enabled=false,ngroups=0),
        microphysics=MicrophysicsConfig(eos=:ideal,opacity=:constant,kinetics=:none,
            include_deuterium=false,include_h2_ali=false,include_nucnet=false,include_neutrinos=false),
        convection=ConvectionConfig(enabled=false))
    bc,L = BoundarySpec(inner_kind=:wall,outer_kind=:wall),EqLayout(cfg)
    # Match Run 108's first logarithmic width, varying only the uniform core.
    ratio = 1719432707.3913715/1611879204.300473
    r = 1e9 .* vcat((0:n)./n,ratio.^(1:5))
    nz = length(r)-1
    st = SimState(nz,cfg)
    st.r .= r
    st.T .= 1000.
    st.rho .= 1.
    st.m .= (4π/3).*r.^3
    u = sign .* r .* 0.01
    u[end] = 0.
    function evaluate(factor)
        st.u .= factor .* u
        old = build_old_stage(st,cfg)
        sc = Titan.Residuals.compute_scales(st,cfg)
        δ = zeros((nz+1)*L.neqn)
        R = similar(δ)
        sink = Dict{Symbol,Any}()
        residual!(R,δ,st,old,sc,cfg,bc,L,1.,1.;diag_out=sink)
        return R[L.it:L.neqn:nz*L.neqn],sink[:momentum].advection[1:nz-1]
    end
    zero_row,_ = evaluate(0.)
    gas,adv = evaluate(1.)
    frame = Titan.ExplorerFrame.explorer_frame(st,cfg;bc)
    twice,_ = evaluate(2.)
    # Cancel constant storage and linear enthalpy flux. The kinetic
    # energy residual is cubic under positive velocity rescaling.
    kinetic = (twice .- 2 .* gas .+ zero_row)./6
    dm = diff(st.m)
    M = (dm[1:end-1]+dm[2:end])./2
    F = 4π .* r.^2 .* u
    dM = (F[1:end-2]-F[3:end])./2
    v = u[2:end-1]
    fields = Dict(k=>f for (k,_,f) in frame.fields)
    @test fields["mom_mass_term"][1:end-1] ≈ -v .* dM ./ M
    @test fields["mom_du_dt"][1:end-1] ≈ fields["mom_net"][1:end-1] .- v .* dM ./ M
    @test all(isnan(fields[k][end]) for k in ("mom_mass_term","mom_du_dt"))
    work = v .* M .* adv .- 0.5 .* v.^2 .* dM
    B = (adv .- v .* dM ./ M) ./ (-v.^2 ./ r[2:end-1])
    return (;B,kinetic,work,central_scale=abs(F[2])*v[1]^2)
end

@testset "Fixed spherical momentum and kinetic transport" begin
    for n in (4,15), sign in (-1,1)
        s = sample(n,sign)
        scale = sum(abs,s.work)
        @test all(isfinite,s.B)
        # Equal radial widths and linear inflow give B=15/8 in the
        # unsmoothed limit. The smooth minimum moves phi by 5e-9.
        # Outflow uses the first-order reconstruction at the centre.
        @test s.B[1] ≈ (sign<0 ? 15/8+1.5e-8 : 45/32) rtol=64eps()
        # Regression values for the join prior to sharing the flux code.
        join = n==4 ? (0.8700450127305731,1.0899350024714083) :
                      (1.005211430964027,1.00161584776467)
        @test s.B[n] ≈ join[sign<0 ? 1 : 2] rtol=128eps()
        # At the origin the excess energy flux at face 2 is |F|u²/8.
        # Inflow adds half the smooth-min offset. Outflow has a
        # first-order donor contribution of |F|u²/4 with opposite flux.
        expected = sign<0 ? 1/8+2.5e-9 : 1/8
        @test -s.kinetic[1]/s.central_scale ≈ expected rtol=1e-11
        @test sum(s.work)<0
        # Allow for differencing the three gas residuals and summation
        # over the closed grid. Normalize by gross work to avoid cancellation.
        @test abs(sum(s.work)-sum(s.kinetic)) <= 64eps()*scale
    end
end

@testset "Kinetic flux uses the donor on either side" begin
    F = [0.,2.,-3.,0.]
    function divergence(u)
        [Titan.Residuals._kinetic_divergence(F,u,k,3) for k in 1:3]
    end
    u = [0.,1.,5.,3.]
    @test divergence(u)==[0.25,-1.75,1.5]
    @test ForwardDiff.jacobian(divergence,u)==[-0.5 0.5 0 0; 0.5 -0.5 -1.5 1.5; 0 0 1.5 -1.5]
end
end
