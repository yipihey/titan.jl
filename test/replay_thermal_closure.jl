# Run against the immutable Run 92 slice and matched-clock reference
# in science-red-verification. The optional policy changes only the
# solver configuration of this isolated replay.
using Titan
using Titan.Config: config_to_dict, config_from_dict, validate_config
using Titan.NewtonKrylov: NKWorkspace
using Titan.Trbdf2: H2Coupling, advance_step!
using LinearAlgebra: BLAS
include("../scripts/experiment.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/replay_tables.jl")

function replay(lit,root,archive,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin = joinpath(root,"pin","prefix.sha256")
    verify_cloud_inputs(root,pin,201,204)
    original = Titan.load_config(joinpath(root,"config.toml"))
    params = config_to_dict(original)
    @assert !haskey(params["solver"],"correct_thermal_groups")
    params["solver"]["correct_thermal_groups"] = true
    policy = validate_config(config_from_dict(params))
    @assert config_to_dict(policy)==params
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    tables = replay_tables(lit,original)
    mkdir(out)
    for name in ("capped","corrected","restart")
        enabled = name!="capped"
        cfg = enabled ? policy : original
        if name=="restart"
            st,recovered = Titan.load_checkpoint(joinpath(out,"corrected-202.h5"))
            @assert recovered==cfg
        else
            st,recovered = Titan.load_checkpoint(joinpath(root,"ck","ck_000000201.h5"))
            @assert recovered==original && st.step==201
        end
        L = Experiment.check_layout(st,cfg)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        ref = joinpath(archive,enabled ? "corrected" : "capped","bins-1")
        for step in st.step+1:204
            target,input = Titan.load_checkpoint(joinpath(ref,"step-$step.h5"))
            @assert input==original && target.step==step
            gm = nk.gmres_total
            tries,kept = lines.thermal_trials,lines.thermal_accepted
            timing = @timed advance_step!(st,nk,cfg,bc,L;lines,dt_cap=target.dt)
            res = timing.value
            @assert res.ok && res.mode===:trbdf2 && res.dt_used==target.dt
            @assert isequal(st,target) "Physical state or controller differs at $name step $step"
            trials = lines.thermal_trials-tries
            accepted = lines.thermal_accepted-kept
            @assert enabled ? 0<accepted<=trials : accepted==trials==0
            Titan.save_checkpoint(joinpath(out,"$name-$step.h5"),st,cfg)
            row = (;name,step,newton=res.niters,gmres=nk.gmres_total-gm,trials,accepted,
                   escaped_erg=res.h2.escaped_erg,wall_s=timing.time,allocated=timing.bytes)
            Experiment.append_row(joinpath(out,"checks.csv"),row)
            println(row)
            flush(stdout)
        end
    end
    verify_cloud_inputs(root,pin,201,204)
end

length(ARGS)==4 || error("Expected TABLES SLICE REFERENCE OUTPUT")
replay(ARGS...)
