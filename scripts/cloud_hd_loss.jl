# Offline HD radiation sensitivity. Always launch a fresh process.
# Never point the managed runner at an output of this experiment.
using Titan
using Titan.Trbdf2: H2Coupling
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

const RED_DENSITY = 1.8516069328435103e-18 # g/cm^3, Run 54 initial centre
const AGE_LIMIT = 2.840184e14 # seconds, same ceiling as Run 57

function select_loss(model)
    source = joinpath(pkgdir(Titan),"src","kinetics","PrimordialNet.jl")
    sha = Experiment.digest(source)
    sha=="ec89d2ce032b537a55c57b0aa834c3dc4d82cd5241a73dd2ee7bffc2518322ed" ||
        error("Unexpected rate source")
    model=="control" && return sha
    model=="omit_hd_radiation" || error("Expected control or omit_hd_radiation")
    # Both the group net source and its matched angular emissivity and
    # opacity come from this same function. Include the derivative path.
    @eval Titan.PrimordialNet hd_emission(T,nH,nHD) = zero(T+nH+nHD)
    sha
end

function history(tables,root,out,cfg,bc,model)
    load(k) = archived_cloud_state(root,cfg,k)
    st = load(0)
    st.time==st.time_lo==st.step==0 && st.nh2lev>0 && cfg.microphysics.include_deuterium &&
        cfg.microphysics.include_h2_ali && cfg.radiation.transient_ir && uses_cia(cfg) ||
        error("Expected the original coupled cloud")
    # Keep all initial variables, including the H2 populations. Record the
    # script and mode separately because no solver config encodes an omission.
    for name in ("config.toml","boundary.toml","Manifest.toml")
        cp(joinpath(root,name),joinpath(out,name))
    end
    mkdir(joinpath(out,"ck"))
    function advance(prob,steps,target)
        lines = H2Coupling(tables,prob.st.nz)
        Experiment.run(out,prob,steps,Inf,1,1,target;lines)
        Experiment.restore(out;exact_runtime=true)
    end
    p = advance((;st,cfg,bc),128,load(23).time)
    p.st.time==load(23).time && iszero(p.st.time_lo) || error("Missed first output")
    if model=="control"
        p.st.step==23 || error("Control changed steps before restart")
        p = advance(p,46,AGE_LIMIT)
        p.st.step==69 || error("Wrong control endpoint")
        for k in 0:69
            isequal(archived_cloud_state(out,cfg,k),load(k)) || error("Changed control at step $k")
        end
        println("All 70 control states reproduced exactly")
    else
        # The requested output is the high word of the step 69 time. No
        # state is interpolated. Keep the residual clock offset in analysis.
        p = advance(p,256,load(69).time)
        p.st.time==load(69).time || error("Did not reach the comparison time")
        # Continue only if necessary to bracket the same central density.
        # Four-step batches limit extra work beyond the crossing.
        while p.st.rho[1]<RED_DENSITY && p.st.time<AGE_LIMIT && p.st.step<512
            p = advance(p,4,AGE_LIMIT)
        end
    end
    println((;model,p.st.step,p.st.time,p.st.time_lo,centre=p.st.T[1],rho=p.st.rho[1]))
end

function probe(lit,root,pin,out,model)
    hashes = verify_cloud_inputs(root,pin,0,69)
    for name in ("Manifest.toml","provenance.json")
        Experiment.digest(joinpath(root,name))==hashes[name] || error("Changed $name")
    end
    Experiment.digest(joinpath(pkgdir(Titan),"Manifest.toml"))==hashes["Manifest.toml"] ||
        error("Different Julia environment")
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    tables = replay_tables(lit,cfg)
    mkdir(out)
    sha = select_loss(model)
    Experiment.toml(joinpath(out,"probe.toml"),Dict("model"=>model,
        "diagnostic_only"=>true,"source_provenance"=>hashes["provenance.json"],
        "script_sha256"=>Experiment.digest(@__FILE__),"kinetics_sha256"=>sha,
        "prefix_sha256"=>Experiment.digest(pin),"density_g_cm3"=>RED_DENSITY))
    Base.invokelatest(history,tables,root,out,cfg,bc,model)
    verify_cloud_inputs(root,pin,0,69)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected TABLES RUN PREFIX NEW_DIRECTORY control|omit_hd_radiation")
    probe(ARGS...)
end
