# Recover the local three-atom input without modifying the production
# residual. Replicate each recorded group 2 cooling value before analysis.
include("../scripts/cloud_refined_balance.jl")
include("../scripts/cloud_gas_rows.jl")
using LinearAlgebra: BLAS
include("atomic_replay.jl")

function extract_stage(file,st,old,cfg,bc,L,dt,theta,source)
    sink=_line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    for k in findall(sink[:rad_therm])
        x,E=atomic_inputs(w,st,cfg,sink,k,theta)
        for band in (0,2)
            original=source[(theta,k,band)]
            @assert original.step==1144 && original.prior==old.E[2,k]
            if band==0
                @assert E[2]==original.mean && original.line==w.Λ_line[2,k]
            end
            E[2]=original.mean
            r=atom_solution(x,E,cfg.radiation.edges_ev)
            H,He1,He2=r.H.Λ_bb_g[2],r.He1.Λ_bb_g[2],r.He2.Λ_bb_g[2]
            @assert H+He1+He2==original.line
            Experiment.append_row(file,(;theta,k,band,x...,volume=w.dVθ[k],dm=w.dmθ[k],
                (Symbol("E",g)=>E[g] for g in eachindex(E))...,H,He1,He2,original.line))
        end
    end
end

function extract(lit,root,folder,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    _,cfg,bc=verified_replay_context(root,joinpath(root,"pin","prefix.sha256"),1143:1146)
    replay_tables(lit,root)
    init=archived_cloud_state(root,cfg,1143)
    mid,c=Titan.load_checkpoint(joinpath(folder,"tr-only-1144.h5"))
    last,d=Titan.load_checkpoint(joinpath(folder,"trial-1144.h5"))
    @assert c==d==cfg && init.r==mid.r==last.r && last.dt==init.dt_next
    source=Dict((r.theta,Int(r.k),Int(r.band))=>r for r in numeric_table(joinpath(folder,"material.csv"))
                if r.g==2 && r.band in (0,2))
    L=Experiment.check_layout(init,cfg)
    old=build_old_stage(init,cfg)
    bdf=Titan.Trbdf2.combine_bdf2_old(init,mid,cfg;bc,old_n=old)
    extract_stage(out,mid,old,cfg,bc,L,Titan.Trbdf2.GAMMA*last.dt,0.5,source)
    extract_stage(out,last,bdf,cfg,bc,L,Titan.Trbdf2.C2*last.dt,1.,source)
    @assert length(numeric_table(out))==length(source)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    install_reader()
    Base.invokelatest(extract,ARGS...)
end
