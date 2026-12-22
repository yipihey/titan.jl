# Replay the same quarter steps at one-decade changes in the two stopping
# tolerances. Control must reproduce a verified refinement before trials.
include("refine_cloud_step.jl")

function trial_config(cfg,nt,ht)
    d = Titan.Config.config_to_dict(cfg)
    d["solver"]["newton_tol"] = nt
    d["solver"]["h2_coupling_tol"] = ht
    trial = Titan.Config.config_from_dict(d)
    Titan.Config.config_to_dict(trial)==d || error("Configuration changed on roundtrip")
    trial
end

function fixed_interval(tables,bc,initial,reference,cfg,duration,out,label)
    st,stage = copy(initial),copy(initial)
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    tag = (;label,newton=cfg.solver.newton_tol,line=cfg.solver.h2_coupling_tol)
    for i in 1:4
        before,gm,transfers = copy(st),nk.gmres_total,lines.transfers
        goal = Titan.State.clock_after(refinement_clock(initial)...,duration*(i/4))
        cap = refinement_cap(refinement_clock(st),goal,st.dt_next,cfg.solver.dt_min)
        tm = @timed advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
        res = tm.value
        res.ok && res.mode==:trbdf2 && refinement_clock(st)==goal && res.dt_used==cap ||
            error("Trial $label departed from the fixed schedule in bin $i")
        ledger = check_trbdf2_energy(before,stage,st,cfg,bc,res.dt_used;h2=res.h2)
        terms = convection_budget(before,stage,st,cfg,bc,L,res.dt_used).transport
        row = (;tag...,bin=i,time_s=st.time,time_lo_s=st.time_lo,dt_used=res.dt_used,
               res.niters,gmres=nk.gmres_total-gm,transfers=lines.transfers-transfers,
               wall_s=tm.time,bytes=tm.bytes,ledger.imbalance,res.h2.escaped_erg,res.h2.held_erg)
        Experiment.append_row(joinpath(out,"stages.csv"),(;row...,terms...))
    end
    refinement_clock(st)==refinement_clock(reference) && st.r==reference.r || error("Wrong endpoint")
    label=="control" && !isequal(st,reference) && error("Control failed to reproduce refinement")
    rel(a,b) = maximum(abs,(a.-b)./b)
    row = (;tag...,rho=st.rho[1],T=st.T[1],xH2=st.x_chem[I_H2,1],
           max_rho=rel(st.rho,reference.rho),max_T=rel(st.T,reference.T),
           max_xH2=maximum(abs,st.x_chem[I_H2,:]-reference.x_chem[I_H2,:]))
    Experiment.append_row(joinpath(out,"endpoints.csv"),row)
    println(row)
    flush(stdout)
end

function study_tolerances(root,run,refined,out)
    tables = replay_tables(root,run)
    latest,cfg,bc = Experiment.restore(run;exact_runtime=true)
    paths = [joinpath(run,"ck",@sprintf("ck_%09d.h5",i)) for i in (487,488)]
    push!(paths,joinpath(refined,"bins-4.h5"))
    hashes = Experiment.digest.(paths)
    (initial,a),(saved,b),(reference,c) = load_checkpoint.(paths)
    cfg==a==b==c && latest.step>=488 && (initial.step,saved.step,reference.step)==(487,488,491) &&
        refinement_clock(saved)==refinement_clock(reference) || error("Wrong reference")
    mkdir(out)
    Experiment.append_row(joinpath(out,"inputs.csv"),(;start=hashes[1],original=hashes[2],refined=hashes[3]))
    nt,ht = cfg.solver.newton_tol,cfg.solver.h2_coupling_tol
    for (label,n,h) in (("control",nt,ht),("newton",nt/10,ht),("line",nt,ht/10),("both",nt/10,ht/10))
        fixed_interval(tables,bc,initial,reference,trial_config(cfg,n,h),saved.dt,out,label)
        hashes==Experiment.digest.(paths) || error("Reference changed")
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && study_tolerances(ARGS...)
