# Matched starts with separate controller histories and no endpoint resets.
include("graded_metal_step.jl")
using Titan.Trbdf2: _transfer!

function interval(lit,root,out,first_arg,last_arg)
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One thread required")
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    lo,hi = parse.(Int,(first_arg,last_arg))
    0<lo<hi<=latest.step || error("Need a published interval")
    paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in lo-1:hi]
    hashes = Experiment.digest.(paths)
    initial,a = load_checkpoint(first(paths))
    cfg==a && initial.step==lo-1 || error("Invalid start")
    L = Experiment.check_layout(initial,cfg)
    mkdir(out)
    for gpu in (false,true)
        st,stage = copy(initial),copy(initial)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        # Reconstruct the same original field before enabling the predictor.
        enabled[] = false
        sink = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,st.dt_next,1.,nothing)
        _transfer!(lines,sink,cfg,bc)
        lines.ws.pops==st.h2_pops || error("Population mismatch")
        enabled[] = gpu
        for (i,step) in enumerate(lo:hi)
            reference,b = load_checkpoint(paths[i+1])
            cfg==b && reference.step==step || error("Invalid reference")
            prev = copy(st)
            gm,tr,re = nk.gmres_total,lines.transfers,lines.reuses
            midpoint_log,error_log = NamedTuple[],NamedTuple[]
            empty!(passes)
            Predictor.gpu_seconds[] = 0.0
            t = @timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage,midpoint_log,error_log)
            r = t.value
            r.ok && st.step==step && st.r==reference.r || error("Unmatched advance")
            gpu || isequal(st,reference) || error("CPU checkpoint mismatch at $step")
            lines.transfers-tr==length(passes)>0 || error("Untracked line calls")
            r.mode==:trbdf2 || error("Unexpected mode")
            ledger = check_trbdf2_energy(prev,stage,st,cfg,bc,r.dt_used;h2=r.h2)
            closure = maximum(max(p.relative,p.thermal) for p in (lines.midpoint,lines.endpoint))
            closure<=cfg.solver.h2_coupling_tol || error("Stage closure")
            row = (;step,gpu,warmup=step==lo,initial_sha=first(hashes),reference_sha=hashes[i+1],
                r.dt_used,st.dt_next,r.niters,gmres=nk.gmres_total-gm,r.err_est,
                transfers=length(passes),reuses=lines.reuses-re,cpu_passes=sum(p[2] for p in passes),
                fallbacks=count(last,passes),wall_s=t.time,compile_s=t.compile_time,
                predictor_s=Predictor.gpu_seconds[],bytes=t.bytes,
                clock_delta_s=(st.time-reference.time)+(st.time_lo-reference.time_lo),
                max_K=maximum(abs,st.T.-reference.T),central_K=st.T[1]-reference.T[1],
                max_rho_rel=maximum(abs,(st.rho.-reference.rho)./reference.rho),
                max_xH2=maximum(abs,st.x_chem[I_H2,:].-reference.x_chem[I_H2,:]),
                max_pop=maximum(abs,st.h2_pops.-reference.h2_pops),
                closure,ledger.imbalance,r.h2.escaped_erg,r.h2.held_erg)
            Experiment.append_row(joinpath(out,"interval.csv"),row)
            println((;step,gpu,t.time,row.clock_delta_s,row.max_K,row.fallbacks))
            flush(stdout)
        end
    end
    hashes==Experiment.digest.(paths) || error("Reference changed")
end

abspath(PROGRAM_FILE)==(@__FILE__) && interval(ARGS...)
