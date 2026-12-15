# Test just the fixed residual cap in 5c940226, with the Run 63
# production direction correction and all physical equations unchanged.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a separate Julia process")
include("refine_cloud_step.jl")
include("verified_cloud.jl")

const strict = Ref(false)
const events = NamedTuple[]
const calls = Ref(0)

@inline function compare_cap(predicate,node,row,tol,site,q,threshold,d,residual,old,weight,scale,cap,a,b)
    calls[] += 1
    held = predicate(q,threshold,d,residual,old,weight,scale,cap,a,b)
    fixed = predicate(q,threshold,d,residual,old,weight,scale,0.05*tol,a,b)
    if held != fixed
        held || error("Tightening a cap cannot add a constraint")
        push!(events,(;node,row,site,q,d,residual,weight,scale,cap,fixed_cap=0.05*tol))
    end
    strict[] ? fixed : held
end

function instrument(root)
    rel = "src/solver/ActiveSet.jl"
    file = joinpath(pkgdir(Titan),rel)
    Experiment.digest(file)==Experiment.digest(joinpath(root,"source",rel))==
        "1cfef50223687b4fdfdfc9eb099292ee5d865a8c8e4f2fcc29966d55cd1d8238" ||
        error("Expected Run 63 active set")
    src = read(file,String)
    for (name,site) in (("_augment_active_floor_mask!",:gmres),("_apply_active_floor_projection!",:band))
        start = first(findfirst("function "*name,src))
        body = src[start:last(findnext("\nend\n",src,start))]
        for (predicate,n) in (("_at_floor",2),("_hold_weak_species",1))
            ref = predicate*"("
            count(ref,body)==n || error("Unexpected decision count")
            body = replace(body,ref=>"Main.compare_cap($predicate,k,idx-off,tol,:$site,")
        end
        Base.include_string(Titan.NewtonKrylov,body,file)
    end
end

function probe(lit,root,pin,out,anchors)
    inputs = sort!(unique(vcat(anchors.-1,anchors,anchors.+1)))
    verify_cloud_inputs(root,pin,inputs)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    tables = replay_tables(lit,root)
    mkdir(out)
    for anchor in anchors
        for trial in (false,true)
            st = archived_cloud_state(root,cfg,anchor-1)
            stage = copy(st)
            L = Experiment.check_layout(st,cfg)
            nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
            lines = H2Coupling(tables,st.nz)
            changed = false
            for k in anchor:anchor+1
                before = copy(st)
                ref = archived_cloud_state(root,cfg,k)
                gm,tr,re = nk.gmres_total,lines.transfers,lines.reuses
                empty!(events)
                calls[] = 0
                strict[] = trial
                res = advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage)
                res.ok && res.mode==:trbdf2 && st.step==k && calls[]>0 || error("Unexpected step")
                changed |= !isempty(events)
                exact = isequal(st,ref)
                exact || (trial && changed) || error("Control mismatch at $k")
                b = check_trbdf2_energy(before,stage,st,cfg,bc,res.dt_used;h2=res.h2)
                row = (;step=k,trial,exact,checked=calls[],differences=length(events),
                       proposal=before.dt_next,res.dt_used,st.time,st.time_lo,res.err_est,
                       res.niters,gmres=nk.gmres_total-gm,transfers=lines.transfers-tr,reuses=lines.reuses-re,
                       rejected_newton=st.ctrl.n_reject_newton-before.ctrl.n_reject_newton,
                       rejected_error=st.ctrl.n_reject_err-before.ctrl.n_reject_err,
                       b.imbalance,res.h2.escaped_erg)
                Experiment.append_row(joinpath(out,"steps.csv"),row)
                for e in events
                    Experiment.append_row(joinpath(out,"events.csv"),(;step=k,trial,e...))
                end
                trial && !exact && save_checkpoint(joinpath(out,"trial-$k.h5"),st,cfg)
                println(row)
                flush(stdout)
            end
            # The shadow evaluations tested both policies at every call.
            # With identical decisions the whole trajectory is identical.
            changed || break
        end
    end
    verify_cloud_inputs(root,pin,inputs)
end

if !isempty(ARGS) && ARGS[1]=="--refine"
    length(ARGS)==7 || error("Expected --refine TABLES RUN PIN NEW_DIR STEP TRIAL")
    _,lit,root,pin,out,k,trial=ARGS
    step=parse(Int,k)
    verify_cloud_inputs(root,pin,step-1,step)
    instrument(root)
    strict[]=true
    Base.invokelatest(refine_cloud_step,replay_tables(lit,root),root,out,step,[1,2,4];
                      trial_reference=trial,radiation=true)
    verify_cloud_inputs(root,pin,step-1,step)
else
    length(ARGS)>=5 || error("Expected TABLES RUN PIN NEW_DIR ANCHOR...")
    anchors = parse.(Int,ARGS[5:end])
    all(diff(anchors).>=2) || error("Use increasing disjoint pairs")
    instrument(ARGS[2])
    Base.invokelatest(probe,ARGS[1:4]...,anchors)
end
