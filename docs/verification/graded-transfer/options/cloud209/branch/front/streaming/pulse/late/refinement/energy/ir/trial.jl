# Start a separate process. Change only the propagation of the face discrepancy.
include("transport.jl")
file = joinpath(dirname(pathof(Titan)),"hydro","IRPower.jl")
text = read(file,String)
marker = "function _match_ir!(w,geo,out,exits,bath,h,chi,edge,cfg)"
@assert count(marker,text)==1 && count("weight = project(1-wt)",text)==1
body = text[first(findfirst(marker,text)):end]
# Keep the thin constraint unchanged. There the solver already requires lab=ray.
trial = replace(body,marker=>replace(marker,"cfg)"=>"cfg::TitanConfig)"),
                "weight = project(1-wt)"=>"weight = value(wt)<1 ? one(S) : zero(S)")
Base.include_string(Titan.Residuals,trial,file)

function experiment(lit,root,out,step)
    tables = replay_tables(lit,root)
    (;cfg,bc) = Experiment.restore(root)
    step = parse(Int,step)
    k = step==4916 ? 120 : 121
    (start,a),(ref,b) = (load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",n))) for n in (step-1,step))
    @assert a==b==cfg && start.step+1==ref.step==step
    L = Experiment.check_layout(start,cfg)
    which(Titan.Residuals._match_ir!,Tuple{Any,Any,Any,Any,Any,Any,Any,Any,typeof(cfg)}).sig.parameters[end]===typeof(cfg) ||
        error("Inactive trial")
    mkdir(out)
    for n in (1,2,4,8)
        st,stage = copy(start),copy(start)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        for bin in 1:n
            goal = Titan.State.clock_after(refinement_clock(start)...,ref.dt*(bin/n))
            cap = refinement_cap(refinement_clock(st),goal,st.dt_next,cfg.solver.dt_min)
            before = copy(st)
            res = advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
            info = (;step,bins=n,bin,dt_used=res.dt_used)
            same = res.ok && res.mode===:trbdf2 && refinement_clock(st)==goal && res.dt_used==cap
            println((;info...,same,res.mode,res.niters,res.err_est))
            flush(stdout)
            same || error("Schedule changed")
            ledger = check_trbdf2_energy(before,stage,st,cfg,bc,res.dt_used;h2=res.h2)
            old = build_old_stage(before,cfg)
            history = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
            observer = observe_ir(info,k,cfg,bc,L,out)
            for (s,p,θ,h,rows) in ((stage,old,0.5,GAMMA*cap,lines.midpoint_rows),
                                   (st,history,1.,C2*cap,lines.endpoint_rows))
                measure(s,p,cfg,bc,L,h,θ,rows,k,old;observe_ir=observer)
            end
            row = (;info...,st.time,st.time_lo,T=st.T[k],x=st.x_chem[I_H2,k],
                   ledger.imbalance,res.niters,res.err_est,lines.transfers,gmres=nk.gmres_total)
            Experiment.append_row(joinpath(out,"path.csv"),row)
        end
        @assert refinement_clock(st)==refinement_clock(ref)
        save_checkpoint(joinpath(out,"bins-$n.h5"),st,cfg)
    end
end
experiment(ARGS...)
