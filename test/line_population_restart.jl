# First, no solver hooks. Verify the next step with the live cache and
# from the saved endpoint alone. Then test the prototype in the same
# Julia process to isolate population starts from build differences.
include("line_population_trial.jl")

function replay(lit,root,prototype,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    base = Titan.load_config(joinpath(root,"config.toml"))
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    load(i) = archived_cloud_state(root,base,i)
    example,method = Titan.load_checkpoint(prototype)
    @assert example.step==347 && method.solver.h2_iteration===:midpoint_secant
    d = config_to_dict(base)
    d["solver"]["h2_iteration"] = "midpoint_secant"
    @assert config_from_dict(d)==method
    d["solver"]["h2_local_start"] = true
    cfg = config_from_dict(d)
    mkdir(out)
    frames = Dict{Int,Titan.ExplorerFrame.ExplorerFrameData}()
    function run(name,s,goals)
        dir = mkdir(joinpath(out,name))
        function observe(st,nk)
            path = joinpath(dir,"trial-$(st.step).h5")
            snapshot,config = Titan.load_checkpoint(path)
            @assert config==cfg && isequal(st,snapshot)
            lines = H2Coupling(replay_tables(lit,root),st.nz)
            frame = Titan.ExplorerFrame.explorer_frame(snapshot,config;bc,lines)
            @assert isequal(snapshot.h2_pops,lines.ws.pops)
            if name=="straight"
                frames[st.step] = frame
            else
                ref = frames[st.step]
                @assert isequal(frame.fields,ref.fields) && frame.scal_names==ref.scal_names
                @assert isequal(frame.scalars,ref.scalars)
                println("Matched ",length(frame.fields)," profiles and ",length(frame.scalars)," scalars")
            end
        end
        advance_window(lit,root,dir,s,cfg,bc,goals,j->false;balanced=true,observe)
        s
    end
    goals = [_clock(load(i)) for i in (347,348)]
    final = run("straight",load(346),goals)
    saved,c = Titan.load_checkpoint(joinpath(out,"straight","trial-347.h5"))
    @assert c==cfg
    println("Original prototype identical across builds = ",isequal(saved,example))
    resumed = run("restart",copy(saved),[last(goals)])
    @assert saved.step==347 && final.step==resumed.step==348 && isequal(final,resumed)
    println("Exact continuation at 348")
    flush(stdout)
    saved
end

function archived_method(root,path,name;arguments="",supported)
    @assert !isempty(supported)
    pinned_method(joinpath(root,"source","src",path),name;arguments,supported)
end

integrated = replay(ARGS...)
install_trial(ARGS[2];source=archived_method)
out = joinpath(ARGS[4],"prototype")
Base.invokelatest(trial,ARGS[1],ARGS[2],out,"347","both")
reference,_ = Titan.load_checkpoint(joinpath(out,"both","trial-347.h5"))
@assert integrated.step==reference.step==347 && isequal(integrated,reference)
println("Matched the prototype and integrated solver in the same build")
flush(stdout)

# Run 97 uses an earlier thermal recovery. Restore just that proposal
# and acceptance routine in this process and repeat from the same input.
for name in ("_thermal_proposal!", "_correct_thermal_groups!")
    file,body = archived_method(ARGS[2],"solver/ThermalClosure.jl",name;
        supported=("3781736b3a87e0f8407e20d9e3f8bea76990de595ab46bed8eaad3fd6e7c58dc",))
    Base.include_string(TR,body,file)
end
oldout = joinpath(ARGS[4],"original")
Base.invokelatest(trial,ARGS[1],ARGS[2],oldout,"347","both")
include("line_population_compare.jl")
compare_population_replays(ARGS[4],ARGS[3])
