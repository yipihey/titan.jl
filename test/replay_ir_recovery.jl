# Verify the solver implementation against isolated trials from step 673.
# This file does not replace any Titan method.
using Titan
using Titan.Config: config_from_dict, config_to_dict
using Titan.Trbdf2: H2Coupling
using Titan.EnergyLedger: check_trbdf2_energy
using LinearAlgebra: BLAS
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/replay_tables.jl")

function replay(lit,root,archive,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    initial,base=load_checkpoint(joinpath(root,"ck","ck_000000673.h5"))
    @assert initial.step==673 && base==load_config(joinpath(root,"config.toml"))
    @assert base.radiation.transient_ir && base.solver.correct_thermal_groups
    tables=replay_tables(lit,base)
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    mkdir(out)
    for name in ("recovery","both")
        ref=joinpath(archive,name)
        goal,c=load_checkpoint(joinpath(ref,"accepted.h5"))
        mid,d=load_checkpoint(joinpath(ref,"mid-1.h5"))
        @assert c==d==base && goal.dt==initial.dt_next
        settings=config_to_dict(base)
        @assert !haskey(settings["radiation"],"reconstruct_ir")
        name=="both" && (settings["radiation"]["reconstruct_ir"]=true)
        cfg=validate_config(config_from_dict(settings))
        s,stage=copy(initial),copy(initial)
        L=Experiment.check_layout(s,cfg)
        nk=NKWorkspace(L.neqn,s.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines=H2Coupling(tables,s.nz)
        res=advance_step!(s,nk,cfg,bc,L;lines,st_g_out=stage)
        @assert res.ok && res.mode===:trbdf2 && s.dt==initial.dt_next
        @assert isequal(s,goal) && isequal(stage,mid)
        @assert 0<lines.thermal_accepted<=lines.thermal_trials
        file=joinpath(out,name*".h5")
        save_checkpoint(file,s,cfg)
        restored,config=load_checkpoint(file)
        @assert isequal(restored,s) && cfg==config
        b=check_trbdf2_energy(initial,stage,s,cfg,bc,s.dt;h2=res.h2)
        budget=Experiment.radiation_budget(s,L,lines,res)
        record=(;name,dt=s.dt,error=res.err_est,newton=res.niters,gmres=nk.gmres_total,
            transfers=lines.transfers,trials=lines.thermal_trials,accepted=lines.thermal_accepted,
            b.dE_tot,b.flux_work,b.src_net,b.imbalance,res.h2.escaped_erg,
            radiation_abs_erg=budget.absolute_erg)
        Experiment.append_row(joinpath(out,"checks.csv"),record)
        println(record)
        flush(stdout)
    end
end

replay(ARGS...)
