# Fixed accepted interval. Separate rejection overhead from local chemistry accuracy.
include("graded_tolerance.jl")

function attempt(tables,bc,cfg,initial,ref,out,label,cap)
    st,stage = copy(initial),copy(initial)
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    tm = @timed advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
    r = tm.value
    matched = r.ok && r.mode==:trbdf2 && st.dt==ref.dt && refinement_clock(st)==refinement_clock(ref)
    tag = (;label,tol=cfg.solver.newton_tol)
    row = (;tag...,matched,cap,dt=r.dt_used,r.niters,gmres=nk.gmres_total,lines.transfers,
           wall=tm.time,compile=tm.compile_time,bytes=tm.bytes)
    Experiment.append_row(joinpath(out,"work.csv"),row)
    println(row)
    flush(stdout)
    if label=="original"
        matched && isequal(st,ref) || error("Control did not reproduce")
    end
    matched || return
    dt = st.dt
    shells = 12:19
    old = build_old_stage(initial,cfg)
    bdf = combine_bdf2_old(initial,stage,cfg;bc,old_n=old)
    tr = front_stage(stage,old,cfg,bc,L,GAMMA*dt,0.5,shells)
    ep = front_stage(st,bdf,cfg,bc,L,C2*dt,1.,shells)
    for (k,a,b) in zip(shells,tr,ep)
        term(f) = dt*(GAMMA*(1+B_BDF)*getproperty(a,f)+C2*getproperty(b,f))/b.g
        x0,x = initial.x_chem[I_H2,k],st.x_chem[I_H2,k]
        dx = x-x0
        adv = term(:adv)-x0*term(:dm)
        mix = term(:mix)
        inferred = dx-adv-mix
        raw = term(:chem)
        tr_error = dt*GAMMA*(1+B_BDF)*a.residual/b.g
        end_error = dt*C2*b.residual/b.g
        result = (;tag...,k,x,T=st.T[k],dx,adv,mix,inferred,raw,gap=inferred-raw,tr_error,end_error,
                  relative_mass_gap=(b.g-old.dm[k])/b.g-term(:dm),
                  delta_x=x-ref.x_chem[I_H2,k],delta_T=st.T[k]-ref.T[k])
        Experiment.append_row(joinpath(out,"balance.csv"),result)
    end
end

function test_front(lit,root,out)
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",k)) for k in (705,706)]
    hashes = Experiment.digest.(paths)
    (s,a),(ref,b) = load_checkpoint.(paths)
    cfg==a==b && s.step==705 && ref.step==706<=latest.step && s.r==ref.r &&
        cfg.mesh.mode===:eulerian && cfg.convection.enabled || error("Invalid reference")
    mkdir(out)
    Experiment.append_row(joinpath(out,"inputs.csv"),(;start=hashes[1],stop=hashes[2]))
    attempt(tables,bc,cfg,s,ref,out,"original",Inf)
    for (label,f) in (("capped",1),("tight",10),("tighter",100))
        trial = trial_config(cfg,cfg.solver.newton_tol/f,cfg.solver.h2_coupling_tol)
        attempt(tables,bc,trial,s,ref,out,label,ref.dt)
    end
    hashes==Experiment.digest.(paths) || error("Reference changed")
end

abspath(PROGRAM_FILE)==(@__FILE__) && test_front(ARGS...)
