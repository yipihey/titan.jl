# Compare an uninstrumented candidate solver to the offline search, then
# restart it with new workspaces from its own intermediate checkpoint.
using Titan, TOML
using Titan.Trbdf2: H2Coupling, advance_step!
using Titan.EnergyLedger: check_trbdf2_energy
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")
include("cloud_refinement.jl")
include("cloud_window_steps.jl")

function replay_candidate(lit,root,pin,ref,out,first,last,restart)
    first < restart < last || error("Expected an interior restart")
    verify_cloud_inputs(root,pin,first,last)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    latest.step >= last || error("Incomplete reference")
    goal = _clock(archived_cloud_state(root,cfg,last))
    mkdir(out)
    native = joinpath(out,"native")
    function trial(dir,k)
        st,c = Titan.load_checkpoint(joinpath(dir,"trial-$k.h5"))
        c==cfg && st.step==k || error("Invalid comparison checkpoint")
        st
    end
    function evolve(s,path,reference)
        mkdir(path)
        function compare(st,nk)
            k = st.step
            isequal(trial(path,k),st) || error("Checkpoint round trip failed at $k")
            exists = isfile(joinpath(reference,"trial-$k.h5"))
            match = exists && isequal(trial(reference,k),st)
            Experiment.append_row(joinpath(path,"verify.csv"),(;step=k,exists,match,
                projected_total=nk.n_projected,refits_total=nk.n_refits))
        end
        advance_window(lit,root,path,s,cfg,bc,[goal],i->false;allow_be=true,observe=compare)
        s.step
    end
    final = evolve(archived_cloud_state(root,cfg,first),native,ref)
    final > restart || error("No interior restart")
    cold = joinpath(out,"restart")
    repeated = evolve(trial(native,restart),cold,native)
    verify_cloud_inputs(root,pin,first,last)
    final==repeated || error("Different restart step count")
    for k in restart+1:final
        isequal(trial(cold,k),trial(native,k)) || error("Different restart at $k")
    end
    println("Exact restart through step $final")
end

length(ARGS)==8 || error("Expected LIT RUN PREFIX OFFLINE OUT FIRST LAST RESTART")
replay_candidate(ARGS[1:5]...,parse.(Int,ARGS[6:8])...)
