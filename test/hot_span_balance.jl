# Reconstruct the gas, radiation and mechanical terms. Isolate the effect of
# dropping the low words from absorption at fixed solved fields.
include("hot_ledger.jl")

function exchange_terms(io,seq,st,old,cfg,bc,L,dt,θ)
    sink=_line_snapshot(st,old,cfg,bc,L,dt,θ,nothing)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    history=similar(st.ir_history)
    Titan.TimeRays.endpoint!(history,old.ir,sink[:ir_trial],θ)
    @assert history==st.ir_history && w.En==st.E && w.E_lo==st.E_lo
    for k in 1:st.nz, g in 1:L.ng
        q=Titan.Residuals._group_exchange(w,old,g,k,θ,true)
        high=Titan.Residuals._group_exchange(w,old,g,k,θ,false)
        row=(;seq,theta=θ,k,g,dm=w.dmθ[k],opacity=w.kap_E[g,k],emissivity=w.emiss[g,k],
             energy=w.En[g,k],tail=w.E_lo[g,k],prior=old.E[g,k],prior_tail=old.ir.energy_lo[g,k],
             q,high)
        position(io)==0 && println(io,join(keys(row),','))
        println(io,join(values(row),','))
    end
end

function budget(lit,root,dir,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    manifest=joinpath(root,"pin","prefix.sha256")
    target,_,bc=verified_replay_context(root,manifest,1042:1059)
    a,cfg=Titan.load_checkpoint(joinpath(dir,"initial.h5"))
    @assert a.step==1042 && a.nz==101 && cfg.hydro.compatible_gravity_work
    @assert cfg.radiation.compensated_exchange && cfg.radiation.ir_rings==1
    @assert cfg.hydro.gravity==:newtonian && cfg.mesh.mode==:eulerian && bc.outer_kind==:inflow
    L=Experiment.check_layout(a,cfg)
    replay_tables(lit,cfg)
    energy=numeric_table(joinpath(dir,"stage-energy.csv"))
    thermal=numeric_table(joinpath(dir,"thermal.csv"))
    @assert length(thermal)==a.nz*length(energy)
    mkdir(out)
    open(joinpath(out,"exchange.csv"),"w") do io
        for (seq,r) in enumerate(energy)
            b,c=Titan.load_checkpoint(joinpath(dir,"trial-$(a.step+1).h5"))
            mid,d=Titan.load_checkpoint(joinpath(dir,"tr-only-$seq.h5"))
            @assert c==d==cfg && b.step==a.step+1 && a.r==mid.r==b.r
            @assert r.step==1059 && r.seq==seq && b.dt==r.dt_used
            @assert _clock(b)==Titan.State.clock_after(_clock(a)...,b.dt)
            cells=view(thermal,(seq-1)*a.nz+1:seq*a.nz)
            id=(;step=1059,bins=Int(r.bins),seq)
            record_partition(out,id,a,mid,b,cfg,bc,L,r,cells)
            old=build_old_stage(a,cfg)
            history=combine_bdf2_old(a,mid,cfg;bc,old_n=old)
            exchange_terms(io,seq,mid,old,cfg,bc,L,GAMMA*b.dt,0.5)
            exchange_terms(io,seq,b,history,cfg,bc,L,C2*b.dt,1.)
            a=b
        end
    end
    @assert _clock(a)==_clock(target)
    println("verified ",length(energy)," steps")
end

budget(ARGS...)
