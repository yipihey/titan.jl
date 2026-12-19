# Test closure of the dynamic parcel response against the first law.
# Fixed checkpoints only. No changes to the local reaction network or radiation.
include("cloud_energy.jl")
include("parcel_response.jl")
using Titan.LinearResponse: lresp_derivs
include("verified_cloud.jl")

function adiabatic_response(x; radiation=true)
    d = x.d
    th = radiation ? x.full : x.gas
    ρ,T,P = BigFloat.((d.ρ,d.T,th.P))
    ascomplex(z) = Complex{BigFloat}(z.re,z.im)
    pr,pt,er,et = ascomplex.(lresp_derivs(d,x.ω;include_rad=radiation))
    # de = P dρ/ρ². Take the real component only after solving the
    # complex perturbation. No equilibrium Maxwell identity is assumed.
    slope = (P/ρ^2-er)/et
    dp = pr + pt*slope
    γ = Float64(real(ρ*dp/P))
    nad = Float64(real((P/T)*slope/dp))
    cp = Float64(real(et+(P/ρ^2-er)*pt/pr))
    (;gam1=γ,nad,cp)
end

function audit(root,manifest,out,first,last,n;trial=false)
    function observe(st,cfg,bc,ws)
        ng,ns = size(st.E,1),size(st.x_chem,1)
        cfg.convection.fb_eps == 0 && ng > 0 && ns > 0 && bc.ext_halo !== nothing ||
            error("Expected coupled cloud with exact convective complementarity")
        p = [parcel(ws,k,cfg,bc.ext_halo,ng,ns) for k in 1:n+1]
        direct = adiabatic_response.(p)
        for k in 1:n
            x = p[k]
            a = direct[k]
            gas = adiabatic_response(x;radiation=false)
            props(i) = merge(p[i].full,(gam1=direct[i].gam1,))
            alt = face_response(ws,k,props(k),props(k+1),cfg,bc.ext_halo,_tdc_par(cfg))
            row = (;step=st.step,zone=k,omega=x.ω,gamma=x.full.gam1,adiabatic_gamma=a.gam1,
                   nad=x.full.nad,adiabatic_nad=a.nad,cp=x.full.cp,adiabatic_cp=a.cp,
                   gas_gamma=x.gas.gam1,gas_adiabatic_gamma=gas.gam1,
                   gas_cp=x.gas.cp,gas_adiabatic_cp=gas.cp,
                   sup=ws.sup_if[k+1],adiabatic_sup=alt.sup,
                   flux=ws.F_conv[k+1],adiabatic_flux=alt.flux)
            all(isfinite,values(row)) || error("Nonfinite parcel response")
            Experiment.append_row(joinpath(out,"adiabat.csv"),row)
        end
    end
    if trial
        trial_replay(root,manifest,out,first,last,n) do st,cfg,bc,L,sink
            ws = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
            ws.F_conv == sink[:F_conv] && ws.dθ == st.rho && ws.Tθ == st.T && ws.wθ == st.w ||
                error("Trial workspace differs from checkpoint")
            observe(st,cfg,bc,ws)
        end
    else
        verify_cloud_inputs(root,manifest,first,last)
        energy_history(root,out,first,last,n;observe)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    trial = !isempty(ARGS) && first(ARGS)=="--trial"
    trial && popfirst!(ARGS)
    length(ARGS)==6 || error("Expected [--trial] RUN MANIFEST NEW_OUT FIRST LAST SHELL_COUNT")
    audit(ARGS[1:3]...,parse.(Int,ARGS[4:end])...;trial)
end
