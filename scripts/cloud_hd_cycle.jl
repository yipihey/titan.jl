# Neutral H₂/HD cycle at the centre of a cloud with deuterium enabled.
# Reconstruct the three pairs independently of the gas residual, then
# compare with its net H₂ and HD rates. No change of kinetic coefficients.
include("cloud_energy.jl")
include("cloud_colliders.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
using Titan.Residuals: EqLayout
using Titan.Constants: K_BOLTZ, D0_HD_ERG
import Titan.PrimordialNet as Net

# Hold hydrogen and the ionic reservoirs fixed. Solve the two neutral
# D ↔ HD pairs alone. At stationarity the signed exchange equals minus
# the signed association. Evaluate the current without subtracting the
# two large opposing exchange rates.
function neutral_stationary(pool,e,f,a,b)
    total = e+f+a+b
    (;hd=pool*((e+a)/total),current=pool*(e*b-f*a)/total,tau=inv(total))
end

# Isolate arithmetic in the neutral H₂ pair, holding the Float64
# equilibrium constant, log form, and all other channels fixed.
function neutral_rounding(row, m, logK)
    (;step,nH,nH2,h2_net,h2_three) = row
    K = exp(logK)
    floatmin(Float64) <= K < Inf || error("Direct product needs a normal coefficient")
    direct = m*(nH*nH-K*nH2)
    # Compensate the rounded forward product in the fused difference.
    square = nH*nH
    fused = m*(fma(-K,nH2,square)+fma(nH,nH,-square))
    setprecision(BigFloat,256) do
        exact = BigFloat(m)*(BigFloat(nH)^2-exp(BigFloat(logK))*BigFloat(nH2))
        delta(x) = Float64(BigFloat(x)-exact)
        (;step,m,logK,reference=Float64(exact),h2_net,original_error=delta(h2_three),
          direct_error=delta(direct),fused_error=delta(fused),
          net_corrected=Float64(BigFloat(h2_net)-BigFloat(h2_three)+exact))
    end
end

function central_cycle(st,cfg,bc,L; rounding=nothing)
    (;w) = gas_endpoint(st,cfg,bc,L,1)
    shell_cycle(st,cfg,w,1;rounding)
end

function shell_cycle(st,cfg,w,i; rounding=nothing)
    cfg.microphysics.include_deuterium || error("Need an active deuterium network")
    T = st.T[i]
    sp = colliders(st,cfg,i)
    (;nH,nHp,nH2,nHe,nHep,nHepp,nD,nDp,nHD,ne) = sp
    par = hasproperty(cfg.microphysics,:h2_spectrum) ?
        Titan.FreeEnergyEOS.eos_parameters(cfg.microphysics) : Net.DEFAULT_HSPAR
    eq = Net.equilibrium_constants(T,nH2,nH,nHp,nHe,nHep,nHepp,ne;par)
    logHD = eq.lnK_H2_noexp - D0_HD_ERG/(K_BOLTZ*T)
    # Require the molecular availability guards to be inactive.
    gate = exp(-25*(T*1e-6)^2)
    for (n,ion,total) in ((nH,nHp,sp.nH_tot),(nD,nDp,sp.nD_tot))
        limit = 1e6*Net._scx(-eq.lnK_H,ion,ne) + 1e3*total*gate
        Net._smooth_min4(n,limit)==n || error("Active molecular guard")
    end
    k = Net.k4_pss(T)
    m = k*nH + (0.125*k)*nH2 + Net.k32_ga08(T)*nHe
    h2_three = m*(nH*nH - Net._xexp(eq.lnK_H2,nH2))
    hd_three = m*(nH*nD - Net._xexp(logHD,nHD))
    forward = Net.hd_k54(T)*nD*nH2
    reverse = Net.hd_k55(T)*nHD*nH
    ionic = Net.hd_k52(T)*nDp*nH2 - Net.hd_k53(T)*nHD*nHp
    exchange = (forward-reverse) + ionic
    h2_net = w.dx_dt[I_H2,i]*sp.nH_tot/2
    hd_net = w.dx_dt[I_HD,i]*sp.nD_tot
    # Detailed balance of both association reactions fixes the required
    # exchange ratio irrespective of the densities of H, D, H₂ and HD.
    required = exp(eq.lnK_H2-logHD)
    fitted = Net.hd_k54(T)/Net.hd_k55(T)
    e,f = Net.hd_k54(T)*nH2,Net.hd_k55(T)*nH
    a,b = m*nH,m*exp(logHD)
    pool = nD+nHD
    steady = neutral_stationary(pool,e,f,a,b)
    # Sensitivities only. Alter one rate at a time to close the neutral
    # cycle. These are not alternative kinetic solutions of the cloud.
    ratio = fitted/required
    rev = neutral_stationary(pool,e,f*ratio,a,b)
    fwd = neutral_stationary(pool,e/ratio,f,a,b)
    assoc = neutral_stationary(pool,e,f,a,b/ratio)
    gross = m*nH^2
    row = (;step=st.step,time_s=st.time,time_lo_s=st.time_lo,T,sp.nH_tot,sp.nD_tot,
           nH,nH2,nD,nHD,forward,reverse,ionic,exchange,h2_three,hd_three,
           h2_net,hd_net,h2_rest=h2_net-(h2_three-exchange),
           hd_rest=hd_net-(hd_three+exchange),required,fitted,ratio,gross,
           e,f,a,b,steady_hd=steady.hd,steady_current=steady.current,tau_s=steady.tau,
           rev_hd=rev.hd,rev_current=rev.current,fwd_hd=fwd.hd,fwd_current=fwd.current,
           assoc_hd=assoc.hd,assoc_current=assoc.current)
    all(isfinite,values(row)) || error("Nonfinite cycle")
    isnothing(rounding) || Experiment.append_row(rounding,neutral_rounding(row,m,eq.lnK_H2))
    row
end

function inspect_cycle(tables,root,pin,out,first,last; audit=false)
    ref,cfg,bc = verified_replay_context(root,pin,first:last)
    replay_tables(tables,cfg)
    L = Experiment.check_layout(ref,cfg)
    mkdir(out)
    rounding = audit ? joinpath(out,"rounding.csv") : nothing
    for k in first:last
        st = archived_cloud_state(root,cfg,k)
        Experiment.append_row(joinpath(out,"cycle.csv"),central_cycle(st,cfg,bc,L;rounding))
    end
    verify_cloud_inputs(root,pin,first,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    audit = length(ARGS)==7 && last(ARGS)=="--rounding"
    length(ARGS)==6 || audit || error("Expected TABLES RUN PIN NEW_OUT FIRST LAST [--rounding]")
    inspect_cycle(ARGS[1:4]...,parse.(Int,ARGS[5:6])...;audit)
end
