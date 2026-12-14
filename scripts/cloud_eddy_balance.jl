# Compare two algebraic forms of the v1 eddy flux on saved states. This
# diagnostic does not advance the solver or alter its transport coefficients.
include("cloud_energy.jl")
using Titan.TDC: tdc_mlt_zeta, tdc_local
using Titan.Residuals: _tdc_par
include("verified_cloud.jl")

function balance_row(st,cfg,bc,w,k)
    j = k + 1
    pair(x) = (x[k]+x[j])/2
    rho,T,cp = pair(st.rho),pair(st.T),pair(w.cp_z)
    speed,a,U,ell = st.w[j],w.a_if[j],w.U_if[j],w.ell_if[j]
    sup = w.sup_if[j]
    speed >= 0 && min(a,U,ell,rho,T,cp) > 0 || error("Expected positive eddy scales")
    # B = 2 U a is a speed. At the local positive root, w²+B w = a² sup.
    # Only at that root can we substitute w²/a² for the parcel contrast.
    B = 2U*a
    factor = rho*cp*T*cfg.convection.alpha_mlt/2
    at_speed(v) = factor*v*sup*(v/(v+B))
    local_w = sup > 0 ? a*tdc_mlt_zeta(U,sup) : missing
    local_flux = ismissing(local_w) ? missing : at_speed(local_w)
    # Keep the solver's own stress convention. The counterfactual
    # equilibrium pressure need not be the one that produced sup.
    row = (;step=st.step,zone=k,time_s=st.time,rho,T,cp,ell,kap=pair(w.kap_z),
           speed,a,U,sup,local_acc=tdc_local(speed,a,U,sup,ell,_tdc_par(cfg)),flux=w.F_conv[j],
           loss_time_s=ell/(2B),efficiency=speed/(speed+B),
           at_speed_flux=at_speed(speed),local_w,local_flux)
    all(x -> ismissing(x) || isfinite(x),values(row)) || error("Nonfinite eddy diagnostic")
    row
end

function balance_history(root,manifest,out,first,last,n)
    verify_cloud_inputs(root,manifest,first,last)
    function observe(st,cfg,bc,w)
        for k in 1:n
            Experiment.append_row(joinpath(out,"balance.csv"),balance_row(st,cfg,bc,w,k))
        end
    end
    energy_history(root,out,first,last,n;observe)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (6,7) || error("Expected RUN MANIFEST NEW_OUT FIRST LAST SHELL_COUNT [TABLES]")
    include("replay_tables.jl")
    cfg = Titan.load_config(joinpath(ARGS[1],"config.toml"))
    if uses_cia(cfg)
        length(ARGS)==7 || error("This cloud requires TABLES for collision-induced absorption")
        replay_tables(ARGS[7],cfg)
    end
    balance_history(ARGS[1:3]...,parse.(Int,ARGS[4:6])...)
end
