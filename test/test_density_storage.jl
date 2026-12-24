module DensityStorageTests
using Test, ForwardDiff, HDF5
include("../scripts/background_balance.jl")
using Titan.Trbdf2: B_BDF, combine_bdf2_old
using Titan.Residuals: _mass_storage, _internal_storage, _density_update
using Titan.Residuals: _tracer_transport
using Titan.Trbdf2: _fraction_history

@testset "Compensated tracer transport" begin
    for q in (0.75996, 1.92e-5, 0.06, 1e-30)
        mn, mg = 8.806895628838776e36, 8.8068956288398e36
        ms = mg + B_BDF*(mg-mn)
        @test _fraction_history(q,q,mg,mn,ms,true) == q
        # A sub-spacing mass change must still carry the same fraction.
        dm = eps(mg)/4
        @test _tracer_transport(q,q,mg,mg,1.,0.,0.,q,q,dm,true) == q*dm
        @test iszero(_tracer_transport(q,q,mg,mn,1.,mg-mn,0.,q,q,0.,true))
        @test _fraction_history(q,q,mg,mn,ms,false) ==
              (mg*q + B_BDF*(mg*q-mn*q))/ms
    end
    # Compare the full conservative expression including its Jacobian.
    function transport(x,compensated)
        m,q,fl,fr,ql,qr = x
        _tracer_transport(q,0.25,m,8.,2.,fl,fr,ql,qr,(m-8.)/2+fr-fl,compensated)
    end
    x = [9.,0.125,-2.,-3.,0.5,0.375]
    @test transport(x,true) == transport(x,false)
    @test ForwardDiff.gradient(z->transport(z,true),x) ==
          ForwardDiff.gradient(z->transport(z,false),x)
end

@testset "Fixed-grid density increments" begin
    (;st,cfg,bc) = bath_state(5,0.1,0.,true)
    settings = Titan.Config.config_to_dict(cfg)
    @test !haskey(settings["hydro"],"compensated_density")
    settings["hydro"]["compensated_density"] = true
    enabled = Titan.Config.config_from_dict(settings)
    @test cfg != enabled
    @test config_from_toml(config_to_toml(enabled)) == enabled
    settings["mesh"]["mode"] = "lagrangian"
    @test_throws ArgumentError Titan.Config.config_from_dict(settings)
    @test_throws DimensionMismatch Titan.State.check_density_storage(st,enabled)
    st.rho_lo = zeros(st.nz)
    legacy = SimState(st.nz,cfg)
    prior = copy(legacy)
    @test_throws ErrorException copyto!(legacy,st)
    @test isequal(legacy,prior)
    old = build_old_stage(st,enabled)
    k = 3
    rho,V,e = st.rho[k],old.dV[k],old.e_int[k]
    dt = 1.
    L = EqLayout(enabled)
    sc = compute_scales(st,enabled;dt)
    d = zeros(L.neqn*(st.nz+1))
    i = (k-1)*L.neqn+L.id
    trial = copy(st)
    # For these dyadic fractions of a density spacing, compare against
    # the represented split state. The products are double-word, so
    # cancellation of one spacing leaves about one word of accuracy.
    for fraction in (1/4,-1/4,3/4,-3/4)
        copyto!(trial,st)
        d[i] = fraction*eps(rho)/rho
        apply_update!(trial,d,sc,L)
        @test !isequal(trial,st)
        a,b = trial.rho[k],trial.rho_lo[k]
        @test a+b==a
        @test (a-rho)+b ≈ fraction*eps(rho) rtol=4eps()
        delta = (BigFloat(a)-rho+b)*V
        @test _mass_storage(a,V,old.gas[k],b) ≈ Float64(delta) rtol=16eps()
        @test _internal_storage(a,V,e,old.gas[k],b) ≈ Float64(delta*e) rtol=32eps()
        R = similar(d)
        S = similar(d)
        residual!(R,d,st,old,sc,enabled,bc,L,dt,1.)
        residual!(S,zero(d),trial,old,sc,enabled,bc,L,dt,1.)
        @test R[i]==S[i]==_mass_storage(a,V,old.gas[k],b)/dt
        @test R[i-L.id+L.it]==S[i-L.id+L.it]
        mid = combine_bdf2_old(st,trial,enabled;bc,old_n=old)
        rebuilt = combine_bdf2_old(st,trial,enabled;bc)
        @test mid.gas==rebuilt.gas
        @test Float64(mid.gas[k].mass-old.gas[k].mass) ≈ Float64(delta)*(1+B_BDF) rtol=32eps()
    end
    function storage(x)
        hi,lo = _density_update(rho,0.,x)
        _internal_storage(hi,V,e,old.gas[k],lo)
    end
    @test ForwardDiff.derivative(storage,0.) ≈ rho*V*e rtol=2eps()
    @test ForwardDiff.derivative(x->_mass_storage(rho,x,old.gas[k],0.),V)==rho
    # Bound the accumulated error by one two-word spacing per update.
    # Here both the initial density and the log increment are dyadic.
    a,b = 1.,0.
    step = 2.0^-58
    for _ in 1:160
        a,b = _density_update(a,b,step)
    end
    @test a>1 && a+b==a
    @test abs(BigFloat(a)+b-exp(BigFloat(step)*160)) < 160*eps()^2
    @test _density_update(a,b,0.)==(a,b)
    for d in (-5.,-log(2.),log(2.),5.)
        x,y = _density_update(a,b,d)
        @test x>0 && x+y==x
        @test x ≈ a*exp(d) rtol=2eps()
    end
    mktempdir() do root
        file = joinpath(root,"trial.h5")
        save_checkpoint(file,trial,enabled)
        @test isequal(load_checkpoint(file),(trial,enabled))
        @test_throws DimensionMismatch save_checkpoint(file,trial,cfg)
        h5open(file,"r+") do f
            write(f["state/rho_lo"],ones(st.nz))
        end
        @test_throws ErrorException load_checkpoint(file)
        trial.rho_lo[k] = NaN
        @test_throws ErrorException save_checkpoint(file,trial,enabled)
    end
end
end
