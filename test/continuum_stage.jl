# Re-evaluate only saved stage states. No perturbed field leaves this process.
include("native_surface_window.jl")
using Titan.Trbdf2: GAMMA, C2, combine_bdf2_old, _group_slope
using Titan.Residuals: idx_E, _ir_storage, _exchange_value

function save_stage(dir,before,stage,st,cfg,L,lines,res)
    save_checkpoint(joinpath(dir,"mid-$(st.step).h5"),stage,cfg)
end

function probe_stage(io,st,old,cfg,bc,L,dt,theta,step)
    # Molecular line losses enter the gas, not these radiation rows.
    # Require exact agreement with the coupled rows in the Python audit.
    sink=_line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert w.En==st.E && w.dmθ==sink[:dm] && w.dVn==w.dVθ==old.dV
    proposal=copy(st)
    sample=NamedTuple[]
    for k in 1:st.nz, g in 1:L.ng
        i=(k-1)*L.neqn+idx_E(L,g)
        energy,prior,mean=st.E[g,k],old.E[g,k],w.Eθ[g,k]
        dm,volume=w.dmθ[k],w.dVn[k]
        opacity,emiss,line=w.kap_E[g,k],w.emiss[g,k],w.Λ_line[g,k]
        residual=sink[:residual][i]
        continuum=_exchange_value(opacity,mean,emiss,energy,prior,theta)*dm
        storage=(g==1 ? _ir_storage(energy,w.ir_lo[k],volume,old,k) :
                 energy*volume-old.E_vol[g,k])/dt
        divergence=w.Aθ[k+1]*w.Fθ[g,k+1]-w.Aθ[k]*w.Fθ[g,k]
        # Reuse the native diagonal at frozen material and transport.
        # Test the nearest representable candidate in all continuum
        # groups. There is no angular update or clipping in this probe.
        slope=_group_slope(volume/dt,theta,dm,opacity)
        @assert energy>=0 && isfinite(slope) && slope>0
        root=energy-residual/slope
        if g>1 && energy>0 && isfinite(root) && root>0
            proposal.E[g,k]=root
        end
        push!(sample,(;step,theta,k,g,dt,dm,volume,energy,prior,mean,opacity,emiss,line,
                       continuum,storage,divergence,residual,slope,trial=proposal.E[g,k]))
    end
    after=_line_snapshot(proposal,old,cfg,bc,L,dt,theta,nothing)
    for row in sample
        i=(row.k-1)*L.neqn+idx_E(L,row.g)
        entry=(;row...,updated=after[:residual][i])
        position(io)==0 && println(io,join(keys(entry),","))
        println(io,join(values(entry),","))
    end
end

function probe(lit,root,dir,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    pin=joinpath(root,"pin","prefix.sha256")
    verify_cloud_inputs(root,pin,425,427)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    replay_tables(lit,cfg)
    before=archived_cloud_state(root,cfg,425)
    L=Experiment.check_layout(before,cfg)
    @assert before.nz==101 && L.ng==6 && cfg.mesh.mode===:eulerian
    open(out,"w") do io
        for record in readlines(joinpath(dir,"steps.csv"))[2:end]
            step=parse(Int,first(split(record,',')))
            stage,c=Titan.load_checkpoint(joinpath(dir,"mid-$step.h5"))
            st,d=Titan.load_checkpoint(joinpath(dir,"step-$step.h5"))
            @assert c==d==cfg && st.step==step==before.step+1
            @assert Titan.State.clock_after(_clock(before)...,st.dt)==_clock(st)
            old_n=build_old_stage(before,cfg)
            old_s=combine_bdf2_old(before,stage,cfg;bc,old_n)
            probe_stage(io,stage,old_n,cfg,bc,L,GAMMA*st.dt,0.5,step)
            probe_stage(io,st,old_s,cfg,bc,L,C2*st.dt,1.,step)
            before=st
        end
    end
    @assert _clock(before)==_clock(archived_cloud_state(root,cfg,427))
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    lit,root,out=ARGS
    for dir in ("free/bins-1","refine/bins-1","refine/bins-2")
        folder=joinpath(out,dir)
        probe(lit,root,folder,joinpath(folder,"probe.csv"))
    end
end
