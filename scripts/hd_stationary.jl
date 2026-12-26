# Offline neutral H, D, H₂, HD balance. Hold T, collider coefficient
# and dissociation constants at their checkpoint values.
include("graded_exchange.jl")
include("hd_spectrum.jl")

function stationary(Htot, Dtot, C, K2, KD, a, b)
    # y = n(H₂), z = n(HD). Stationary HD requires
    # z/Dtot = (a*y + C*H)/(a*y + B), B = C*(H+KD) + b*H.
    # Summing the two molecular equations removes neutral exchange.
    # K2*y = H² + H*Dtot - (H+KD)*z. The positive quadratic root
    # is unique for each H > 0. Bracket the remaining H inventory.
    function composition(H)
        B = C*(H+KD)+b*H
        u = K2*a
        v = K2*B-a*(H^2-KD*Dtot)
        w = H^2*(B+Dtot*b)
        s = sqrt(v^2+4*u*w)
        y = v>0 ? 2*w/(s+v) : (s-v)/(2*u)
        z = Dtot*(a*y+C*H)/(a*y+B)
        (;H,y,z)
    end
    lo,hi = zero(Htot),Htot
    while true
        mid = (lo+hi)/2
        x = composition(mid)
        (mid==lo || mid==hi) && return x
        if mid+2*x.y+x.z < Htot
            lo = mid
        else
            hi = mid
        end
    end
end

function relaxation(x,Dtot,C,K2,KD,a,b)
    # Jacobian in y,z after eliminating H and D by conservation.
    H,y,z = x.H,x.y,x.z
    D = Dtot-z
    jy,jz = a*D+2*b*z, -a*y-b*(H-z)
    p,q = -C*(4*H+K2)-jy,-2*C*H-jz
    r,s = -2*C*D+jy,-C*(D+H+KD)+jz
    det = p*s-q*r
    fast = (sqrt((p-s)^2+4*q*r)-(p+s))/2
    fast>0 && det>0 || error("Unstable stationary branch")
    Float64(inv(fast)),Float64(fast/det)
end

function neutral_probe(st,cfg,k,levels)
    (;rho,T,d,eq,ions,h) = neutral_inputs(st,cfg,k)
    par = R.eos_parameters(cfg.microphysics)
    q = hd_ratios(T,exp(Gas.lnZ_H2(T,0.;par)),hd_moments(levels,T).z)
    guard = neutral_cycle(st,cfg,k).guard
    guard==1 && h.nH_mol==d.nH || error("Density guards active")
    Htot = d.nH+2*d.nH2+d.nHD
    Dtot = d.nD+d.nHD
    C,K2,KD = h.R_3b_neu,exp(eq.lnK_H2),exp(ions.lnK_HD)
    a,b = P.hd_k54(T),P.hd_k55(T)
    inputs = (Htot,Dtot,C,K2,KD,a,b,q.bound)
    all(x->isfinite(x) && x>0,inputs) || error("Invalid coefficients")
    old,ref,clocks,balanced = setprecision(192) do
        H,D,c,k2,kd,f,r,Q = BigFloat.(inputs)
        x = stationary(H,D,c,k2,kd,f,r)
        y = stationary(H,D,c,k2,k2/Q,f,f/Q)
        x,y,relaxation(x,D,c,k2,kd,f,r),relaxation(y,D,c,k2,k2/Q,f,f/Q)
    end
    # Positive means less energy stored in chemical binding at the
    # reference stationary state. No excitation or sensible heat here.
    delta = -((ref.y-old.y)*D0_H2_ERG+(ref.z-old.z)*D0_HD_ERG)
    current = C*(old.H^2-K2*old.y)
    v = Titan.MeshMotion.zone_volume(st.r[k],st.r[k+1],true)
    (;st.nz,st.step,k,T,rho,v,Htot,Dtot,C,K2,KD,a,b,q.bound,st.dt,
      fast=clocks[1],slow=clocks[2],ref_fast=balanced[1],ref_slow=balanced[2],
      H2=d.nH2,HD=d.nHD,old_H=Float64(old.H),old_H2=Float64(old.y),old_HD=Float64(old.z),
      ref_H=Float64(ref.H),ref_H2=Float64(ref.y),ref_HD=Float64(ref.z),
      cycle=Float64(current),delta_binding=Float64(delta/rho),
      delta_over_kT=Float64(delta/((Htot+Dtot)*K_BOLTZ*T)))
end

function probe_cloud(lit,dir,root,out,steps...)
    replay_tables(lit,root)
    levels = hd_inputs(dir).bound
    latest,cfg,_ = Experiment.restore(root;exact_runtime=true)
    cfg.microphysics.h2_spectrum==:racppk && cfg.microphysics.include_deuterium &&
        !ispath(out) || error("Require original network and fresh output")
    for step in parse.(Int,steps)
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        sha = Experiment.digest(path)
        st,c = load_checkpoint(path)
        st.step==step<=latest.step && c==cfg && sha==Experiment.digest(path) || error("Checkpoint mismatch")
        n = st.nz==101 ? 1 : st.nz==137 ? 2 : error("Unknown grid")
        for k in 1:n
            row = neutral_probe(st,cfg,k,levels)
            Experiment.append_row(out,(;row...,sha))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && probe_cloud(ARGS...)
