# Verify a chain of native trial checkpoints and its independent restart.
# Run different angular source choices in separate Julia processes.
include("check_stream_window.jl")

function path_contract(base,path,cfg,mode)
    c=method_contract(base,("cloud_stream_lw_trial.jl","cloud_gas_rows.jl",
                            "stream_lw_block.jl","stream_lw_response.jl"))
    c=incoming_contract(c,path,cfg,mode)
    extra=mode==:matched ? ("cloud_lw_predict.jl","lw_formal_guess.jl") : ("cloud_lw_window.jl",)
    method_contract(c,extra)
end

function inspect_leg(out,path,contract,seed,geo,mode,cfg,bc)
    k=seed.st.step+1
    steps=energy_rows(joinpath(path,"steps.csv"))
    @assert parse.(Int,getproperty.(steps,:step))==collect(k:k+length(steps)-1)
    accepted=inspect_path(out,k,mode,path,contract,seed,geo,length(steps))
    checks=energy_rows(joinpath(path,"verification.csv"))
    restarts=energy_rows(joinpath(path,"restart.csv"))
    previous=seed.st
    for (r,a) in zip(steps,restarts)
        j=parse(Int,r.step)
        @assert r.step==a.step
        state=native_trial(path,j,contract)
        st=state.st
        @assert st.dt_next==parse(Float64,a.dt_next)
        @assert previous.dt_next>=st.dt>0
        rows=filter(x->x.step==r.step,checks)
        material=0
        @assert Set(parse(Float64,x.theta) for x in rows)==Set((0.5,1.))
        for solve in unique(x.solve for x in rows)
            group=filter(x->x.solve==solve,rows)
            @assert last(group).status=="resolved"
            work=parse(Int,first(group).before)+sum(parse(Int,x.after) for x in group)
            @assert work<=cfg.solver.newton_max_iter
            material+=work
        end
        retries=parse(Int,a.newton_rejections)+parse(Int,a.error_rejections)
        @assert (retries==0 ? material==parse(Int,r.niters) : material>=parse(Int,r.niters))
        faces=check_lw(out,j,mode,st,cfg,bc)
        central=first(faces)
        @assert central.face==2 && central.bath==0 && first(st.r)==0
        area=face_area(st.r[2],true)
        Experiment.append_row(joinpath(out,"centres.csv"),
            (;mode,step=j,st.time,st.time_lo,st.dt,st.dt_next,T=st.T[1],rho=st.rho[1],
              xH2=st.x_chem[I_H2,1],E=st.E[3,1],measured=area*central.flux,
              required=area*(C_LIGHT*central.target),defect=area*(C_LIGHT*central.defect),
              checks=length(rows),material,retries,angular=state.data["angular_sha256"]))
        previous=st
    end
    @assert length(steps)==length(restarts)
    accepted
end

function check_path(lit,root,pin,schedule,series,path,out,which,repeat...)
    mode=Symbol(which)
    @assert mode in (:original,:matched) && length(repeat)<=1
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    contract=path_contract(base,path,cfg,mode)
    k=parse(Int,first(energy_rows(joinpath(path,"steps.csv"))).step)
    seed=native_trial(series,k-1,base)
    geo=Rays.geometry(seed.st.r)
    mkdir(out)
    ref=inspect_path(out,k,:reference,series,base,seed,geo,1)
    check_lw(out,k,:reference,ref.state.st,cfg,bc)
    item=inspect_path(out,k,:first,path,contract,seed,geo,1)
    matched(out,k,:reference,ref,mode,item)
    mode==:matched && install_matched_snapshot()
    Base.invokelatest(inspect_leg,out,path,contract,seed,geo,mode,cfg,bc)
    if !isempty(repeat)
        replay=only(repeat)
        @assert path_contract(base,replay,cfg,mode)==contract
        start=parse(Int,first(energy_rows(joinpath(replay,"steps.csv"))).step)
        @assert start>k
        anchor=native_trial(path,start-1,contract)
        Base.invokelatest(inspect_leg,out,replay,contract,anchor,geo,:resumed,cfg,bc)
        for r in energy_rows(joinpath(replay,"steps.csv"))
            j=parse(Int,r.step)
            compare_material(native_trial(path,j,contract),native_trial(replay,j,contract))
            @assert isequal(h5open(read,joinpath(path,"step-$j.h5")),
                            h5open(read,joinpath(replay,"step-$j.h5")))
            @assert r==only(filter(a->a.step==r.step,energy_rows(joinpath(path,"steps.csv"))))
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (8,9) || error("Expected TABLES RUN PIN SCHEDULE SERIES PATH OUT SOURCE [RESTART]")
    check_path(ARGS...)
end
