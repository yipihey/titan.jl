# Offline comparison only. Hold H, H+ and H2 fixed at each saved state
# and solve the D <-> D+ <-> HD subsystem analytically. Compare its
# equilibrium to the stationary state including D <-> HD. No feedback.
using Titan
using Titan.PrimordialNet: hd_k50, hd_k51, hd_k52, hd_k53, hd_k54, hd_k55
include("experiment.jl")
include("verified_cloud.jl")
include("cloud_colliders.jl")

function exchange_modes(a,b,c,d)
    all(x -> isfinite(x) && x>0, (a,b,c,d)) || error("Need positive exchange rates")
    # Stationary weights are bd, ad, ac. The two positive decay rates
    # have sum a+b+c+d and product bd+ad+ac. Avoid subtracting near equals.
    product = b*d+a*d+a*c
    fast = (a+b+c+d+hypot(a+b-c-d,2*sqrt(b*c)))/2
    slow = product/fast
    isfinite(fast) && 0 < slow <= fast || error("Unresolved exchange mode")
    (;equilibrium_Dp=a*d/product,equilibrium_HD=a*c/product,slow_s=1/slow,fast_s=1/fast)
end

function stationary_hd(a,b,c,d,e,f)
    # Cofactors of the three-state rate matrix give positive weights.
    # The extra pair e,f can sustain a current around the reaction cycle.
    all(x -> isfinite(x) && x>=0, (e,f)) || error("Invalid neutral exchange rates")
    D = b*d+(b+c)*f
    Dp = a*(d+f)+e*d
    HD = a*c+e*(b+c)
    return HD/(D+Dp+HD)
end

function exchange_history(root,pin,out,last)
    verify_cloud_inputs(root,pin,0,last)
    latest,cfg,_ = Experiment.restore(root)
    cfg.microphysics.include_deuterium && 1<=last<=latest.step || error("Expected a deuterium run")
    ispath(out) && error("Use a fresh output file")
    for k in 0:last
        st,config = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",k)))
        cfg==config && st.step==k && st.r==latest.r && iszero(st.r[1]) ||
            error("Changed grid or configuration")
        T = st.T[1]
        s = colliders(st,cfg,1)
        a,b = hd_k50(T)*s.nHp,hd_k51(T)*s.nH
        c,d = hd_k52(T)*s.nH2,hd_k53(T)*s.nHp
        modes = exchange_modes(a,b,c,d)
        e,f = hd_k54(T)*s.nH2,hd_k55(T)*s.nH
        stationary = stationary_hd(a,b,c,d,e,f)
        0<=stationary<=1 || error("Invalid stationary fraction")
        ion = (c*s.nDp-d*s.nHD)/s.nD_tot
        neutral = (e*s.nD-f*s.nHD)/s.nD_tot
        row = (;step=k,time_s=st.time,time_lo_s=st.time_lo,T_K=T,
               nH=s.nH,nHp=s.nHp,nH2=s.nH2,xDp=st.x_chem[I_DP,1],xHD=st.x_chem[I_HD,1],
               a,b,c,d,modes...,dt_over_slow=k==0 ? missing : st.dt/modes.slow_s,
               ion_per_s=ion,neutral_per_s=neutral,e,f,stationary_HD=stationary)
        Experiment.append_row(out,row)
    end
    verify_cloud_inputs(root,pin,0,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected RUN PIN OUT.csv LAST")
    exchange_history(ARGS[1:3]...,parse(Int,ARGS[4]))
end
