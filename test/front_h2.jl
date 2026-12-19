# Recover H₂ transport and gross neutral reaction rates on accepted stages.
# Inputs are the original cloud_slice and shock_transport_window outputs.
include("check_shock_h2.jl")
using Titan.Residuals: _line_colliders, eos_parameters
using Titan.PrimordialNet: hd_k50, hd_k51, hd_k52, hd_k53, hd_k54, hd_k55
using Titan.Constants: D0_HD_ERG, K_BOLTZ
using LinearAlgebra: BLAS

function neutral_pair(cfg,w,k,sink)
    T = w.Tθ[k]
    d = _line_colliders(cfg,w.dθ[k],view(w.xθ,:,k),view(w.Yθ,:,k))
    @assert d.nH_tot==sink[:nH_tot][k]
    ne = sink[:ne][k]
    eq = Titan.PrimordialNet.equilibrium_constants(
        T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,ne;
        pairs=true,coulomb=true,hs=true,par=eos_parameters(cfg.microphysics))
    # The neutral pair has no radiation argument. Skip the unrelated
    # photodissociation block here and use the actual LW row below.
    q = Titan.PrimordialNet._neutral_h2(T,d,d.nH,ne,eq,Float64[],nothing,0.,0.,Float64)
    @assert q.R_H2_3b_neu==sink[:h2_sources][k].neutral
    # Reconstruct gross products before the near cancellation.
    fm,ds,net = setprecision(BigFloat,256) do
        a = BigFloat(q.R_3b_neu)
        forward = a*BigFloat(q.nH_mol)^2
        reverse = a*exp(BigFloat(eq.lnK_H2))*d.nH2
        Float64(forward),Float64(reverse),Float64(forward-reverse)
    end
    # The solver forms exp(log K + log nH₂) for overflow protection.
    # Retain its rounded product separately to localize cancellation.
    scaled = Titan.PrimordialNet._xexp(eq.lnK_H2,d.nH2)
    logK_HD = eq.lnK_H2_noexp-D0_HD_ERG/(K_BOLTZ*T)
    (;formation=fm,dissociation=ds,net_neutral=net,nH2=d.nH2,nHtot=d.nH_tot,
      coefficient=q.R_3b_neu,logK=eq.lnK_H2,atomic=q.nH_mol,scaled,
      d.nH,d.nHp,d.nD,d.nDp,d.nHD,d.nD_tot,logK_HD,k50=hd_k50(T),k51=hd_k51(T),
      k52=hd_k52(T),k53=hd_k53(T),k54=hd_k54(T),k55=hd_k55(T))
end

function visit_front_stages(visit,lit,root,window,start,counts)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert first(counts)>0 && all(>(0),diff(counts))
    pin = joinpath(root,"pin","prefix.sha256")
    target,cfg,bc = verified_replay_context(root,pin,start:start+1)
    @assert cfg.mesh.mode===:eulerian && cfg.convection.enabled && cfg.microphysics.include_h2_ali
    replay_tables(lit,cfg)
    initial = archived_cloud_state(root,cfg,start)
    L = Experiment.check_layout(initial,cfg)
    clock(st) = (st.time,st.time_lo)
    for n in counts
        a = initial
        dir = joinpath(window,"bins-$n")
        for i in 1:n
            step = start+i
            tr,c = load_checkpoint(joinpath(dir,"tr-only-$step.h5"))
            b,d = load_checkpoint(joinpath(dir,"step-$step.h5"))
            @assert c==cfg==d && a.r==tr.r==b.r && b.step==step
            @assert clock(b)==Titan.State.clock_after(clock(a)...,b.dt)
            old = build_old_stage(a,cfg)
            hist = combine_bdf2_old(a,tr,cfg;bc,old_n=old)
            for (st,prev,h,theta) in ((tr,old,GAMMA*b.dt,0.5),(b,hist,C2*b.dt,1.))
                visit(n,i,st,prev,cfg,bc,L,h,theta)
            end
            a=b
        end
        @assert clock(a)==clock(target) && (n!=1 || isequal(a,target))
        println("Verified $n subdivisions")
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,start:start+1)
end

function front(lit,root,window,out,start,shells,counts)
    @assert !ispath(out) && !isempty(shells)
    visit_front_stages(lit,root,window,start,counts) do n,i,st,prev,cfg,bc,L,h,theta
        sink = _line_snapshot(st,prev,cfg,bc,L,h,theta,nothing)
        w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        for k in shells
            r = h2_stage_row(st,prev,L,h,theta,k,sink)
            pair = neutral_pair(cfg,w,k,sink)
            rates = sink[:h2_sources][k]
            Experiment.append_row(out,(;n,i,r...,eval_mass=w.dmθ[k],rates...,pair...,
                face_in=w.dmdt[k],face_out=w.dmdt[k+1],T_end=st.T[k]))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    front(ARGS[1:4]...,parse(Int,ARGS[5]),parse(Int,ARGS[6]):parse(Int,ARGS[7]),parse.(Int,ARGS[8:end]))
end
