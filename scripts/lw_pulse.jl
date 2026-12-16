# Synthetic initial-value problem for the original, partitioned and
# native LW drivers. Never create a Run 66 restart from this state.
using Titan.Constants: EV_ERG, H_PLANCK
using LinearAlgebra: BLAS

# Optional test cap changes only the interval. Keep the initial pulse
# tied to the original cloud proposal at every temporal resolution.
const pulse_divisions = !isempty(ARGS) && startswith(ARGS[1],"--parts=") ?
    parse(Int,split(popfirst!(ARGS),'=')[2]) : 1
@assert pulse_divisions >= 1

function lw_pulse!(trial,cfg)
    edges=cfg.radiation.edges_ev
    @assert edges[2:3]==[11.2,13.58993546844375]
    width=(edges[3]-edges[2])*EV_ERG/H_PLANCK
    coeff=1.38e-12*C_LIGHT/(4π*1e-21*width)
    # Test amplitude only. A molecule at the continuous maximum of the
    # static, unshielded pulse has exposure 0.1 per proposed cloud step.
    peak=0.1/(coeff*trial.dt_next)
    # Add an isotropic component, leaving F unchanged. The profile
    # x^4 (1-x)^2 peaks at x=2/3 and vanishes with its slope at both
    # boundaries. Integrate it against the spherical volume element.
    primitive(x)=x^7/7-x^8/4+x^9/9
    x=trial.r./last(trial.r)
    E=peak*(729/16)*3 .* diff(primitive.(x))./diff(x.^3)
    @assert all(e->0<e<=peak,E)
    trial.E[3,:] .+= E
    (;peak,coeff)
end

function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,stop,parent)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    @assert ray_rows && capacity==128 && stop==171
    driver=basename(PROGRAM_FILE)
    @assert driver in ("cloud_ir_coupled.jl","cloud_lw_partition.jl","cloud_lw_native.jl")
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    initial=archived_cloud_state(root,cfg,0)
    contract=stream_contract(root,pin,schedule,capacity,true)
    # The native solver has its own source digests. Check the original
    # checkpoint against the original contract before adding trial metadata.
    reader=driver=="cloud_lw_native.jl" ? read_reference : read_stream
    seed,s,history=reader(parent,cfg,initial,contract)
    @assert seed.step==170 && seed.r[1]==0 && bc.rad_outer==:cmb && bc.rad_inner==:reflect
    driver=="cloud_lw_partition.jl" && mark_lw!(contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["pulse"]=Dict("parent"=>Experiment.digest(joinpath(parent,"stream.h5")),
                           "driver"=>driver,"exposure"=>0.1,"parts"=>pulse_divisions)
    trial=copy(seed)
    applied=lw_pulse!(trial,cfg)
    before=copy(trial)
    stage=copy(trial)
    L=Experiment.check_layout(trial,cfg)
    nk=NKWorkspace(L.neqn,trial.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines=H2Coupling(replay_tables(lit,cfg),trial.nz)
    runtime[]=s
    mkdir(dir)
    # The pulse is an initial condition. There is no accepted stage at
    # this point. Its independent IR history belongs to the named parent.
    save_checkpoint(joinpath(dir,"initial.h5"),before,cfg)
    open(io->TOML.print(io,contract;sorted=true),joinpath(dir,"input.toml"),"w")
    Experiment.append_row(joinpath(dir,"input.csv"),(;driver,seed.dt_next,applied...))
    s.calls=0
    gm=nk.gmres_total
    cap=seed.dt_next/pulse_divisions
    measured=@timed advance_step!(trial,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
    r=measured.value
    Experiment.append_row(joinpath(dir,"result.csv"),
        (;r.ok,r.mode,r.dt_used,r.niters,r.err_est,gmres=nk.gmres_total-gm,s.calls))
    @assert r.ok && r.mode==:trbdf2 && trial.step==stop && trial.r==seed.r
    record!(dir,trial,stage,before,L,r,s,measured,nk.gmres_total-gm,cfg,bc)
    s.old=s.endpoint
    remember!(history,s.stages,last(trial.r))
    write_stream(joinpath(dir,"synthetic-171"),trial,cfg,s,history,contract)
    Experiment.append_row(joinpath(dir,"restart.csv"),
        (;step=stop,trial.dt_next,lines.transfers,lines.reuses,
          newton_rejections=trial.ctrl.n_reject_newton-seed.ctrl.n_reject_newton,
          error_rejections=trial.ctrl.n_reject_err-seed.ctrl.n_reject_err,
          slabs=length(history),pieces=length(s.old.pieces),angular=angular_digest(s.old)))
    @assert contract["pulse"]["parent"]==Experiment.digest(joinpath(parent,"stream.h5"))
    verify_cloud_inputs(root,pin,0,23)
end
