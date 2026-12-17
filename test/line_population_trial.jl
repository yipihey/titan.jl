# Trial only. Keep canonical endpoint transfer and replay checks unchanged.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_gas_rows.jl")
include("line_guess.jl")
using LinearAlgebra: BLAS
using Titan.Config: config_to_dict, config_from_dict
const TR = Titan.Trbdf2
const accelerated = Ref(false)
const calls = NamedTuple[]

function install_trial(root;source=source_function)
    h2 = ("c0b821a6b40d93c573dcd0a8b81ecafd4ed82ce43271195b89c793939a77f947",)
    file,body = source(root,"kinetics/H2Material.jl","material_field!";
        supported=("d1559c303db228f6273915e26cd2fc2eb8b009210bcf687b057b3a916475d9ca",))
    key = "stats.converged ||"
    @assert count(key,body)==1
    Base.include_string(Lines,replace(body,key=>"""
        push!(Main.calls,(;warm=get(kwargs,:warm_start,false),stats.niters,stats.max_dp,
                           formal=stats.niters+1,stats.bins,stats.rays))
        """*key),file)
    file,body = source(root,"solver/H2Coupling.jl","_transfer!";supported=h2)
    for (old,new) in (
         "sink,cfg,bc)\n    input"=>"sink,cfg,bc;guess=nothing)\n    input",
         "    field = material_field!"=>"    guess===nothing || Main.local_guess!(lines.ws,input,guess)\n    field = material_field!",
         "tol=1e-12)"=>"tol=1e-12,warm_start=guess!==nothing)",
         "lines.last = _LastTransfer"=>"guess===nothing && (lines.last = _LastTransfer",
         "_LastTransfer(input,field)"=>"_LastTransfer(input,field))")
        @assert count(old,body)==1
        body=replace(body,old=>new)
    end
    Base.include_string(TR,body,file)
    file,body = source(root,"solver/H2Coupling.jl","_solve_stage!";
                                arguments="lines::H2Coupling",supported=h2)
    # A predicted solve cannot close the endpoint. Never warm-start a
    # refresh that can become a checkpoint or enter the replay cache.
    key = "field = _transfer!(lines,sink,cfg,bc)\n        balance"
    @assert count(key,body)==1
    Base.include_string(TR,replace(body,key=>"""
        guess = Main.accelerated[] && (θ==0.5 || predicted) ? field : nothing
        field = _transfer!(lines,sink,cfg,bc;guess)
        balance"""),file)
end

function trial(lit,root,out,number,modes...)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    mkdir(out)
    step = parse(Int,number)
    base = Titan.load_config(joinpath(root,"config.toml"))
    @assert base.solver.h2_iteration===:secant && base.solver.integrator===:trbdf2
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    expected = archived_cloud_state(root,base,step)
    for mode in modes
        @assert mode in ("compile","control","local","mid","both")
        dir = mkdir(joinpath(out,mode))
        st = archived_cloud_state(root,base,step-1)
        d = config_to_dict(base)
        if mode in ("mid","both")
            d["solver"]["h2_iteration"]="midpoint_secant"
        end
        cfg = config_from_dict(d)
        accelerated[] = mode in ("local","both")
        exact = mode in ("compile","control")
        empty!(calls)
        advance_window(lit,root,dir,st,cfg,bc,[_clock(expected)],j->exact;balanced=true)
        @assert _clock(st)==_clock(expected)
        exact && @assert isequal(st,expected)
        for item in calls
            Experiment.append_row(joinpath(dir,"calls.csv"),item)
        end
        # Re-evaluate the saved population assertion in a fresh workspace.
        lines = H2Coupling(replay_tables(lit,root),st.nz)
        saved,c = Titan.load_checkpoint(joinpath(dir,"trial-$(st.step).h5"))
        @assert c==cfg && isequal(st,saved)
        Titan.ExplorerFrame.explorer_frame(saved,c;bc,lines)
        @assert isequal(lines.ws.pops,saved.h2_pops)
        println((;mode,sweeps=sum(r.formal for r in calls[1:end-1])))
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert Base.isprecompiled(Base.PkgId(Titan))
    install_trial(ARGS[2])
    Base.invokelatest(trial,ARGS...)
end
