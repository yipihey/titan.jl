# Run a bounded resolution, time tolerance and mesh study on the same log-spaced
# initial profile with inflow. Keep the numerical tolerances fixed for mesh tests.
# Usage: julia --project=. scripts/study.jl OUTPUT TARGET_SECONDS STEP_BUDGET
include("experiment.jl")
using Titan, TOML
using Titan.StellarDiagnostics: surfaces

function archive_inputs(root, target, budget; extra=String[])
    # Record the executable environment once for the whole matrix.
    repo=dirname(@__DIR__)
    inputs = [joinpath(repo,n) for n in ("bin/titan","Project.toml","Manifest.toml","scripts/experiment.jl",
                                        "scripts/study.jl","scripts/references.jl","scripts/milestones.jl")]
    for name in ("src","subpackages","configs","data"), (d,_,files) in walkdir(joinpath(repo,name)), f in files
        startswith(f, ".") && continue
        # Same exclusion as bin/titan for the unused LTE table and temporary files.
        name == "data" && occursin(r"^fe_lte_X.*_Y.*_Z.*_.*\.h5",f) && continue
        push!(inputs,joinpath(d,f))
    end
    append!(inputs, joinpath.(repo,extra))
    hashes = Dict(relpath(f,repo)=>Experiment.digest(f) for f in inputs)
    for (path, digest) in hashes
        dst = joinpath(root,"source",path)
        mkpath(dirname(dst))
        cp(joinpath(repo,path),dst)
        Experiment.digest(dst) == digest || error("Input changed during setup: $path")
    end
    Experiment.toml(joinpath(root,"study.toml"),Dict("julia"=>string(VERSION),
        "threads"=>Threads.nthreads(),"target_s"=>target,"step_budget"=>budget,
        "commit"=>readchomp(`git -C $repo rev-parse HEAD`),
        "files"=>hashes))
    cp(joinpath(root,"source","Manifest.toml"),joinpath(root,"Manifest.toml"))
end

function study(root, target, budget)
    ispath(root) && error("Give a fresh study directory")
    isfinite(target) && target > 0 && budget > 0 || error("Invalid limits")
    mkdir(root)
    archive_inputs(root, target, budget)
    cases=[(100,:eulerian,0.02),(200,:eulerian,0.02),(400,:eulerian,0.02),
           (100,:eulerian,0.01),(100,:eulerian,0.005),
           (100,:lagrangian,0.02),(100,:adaptive,0.02)]
    failed = String[]
    for (nz,mode,tol) in cases
        name = "$(mode)_$(nz)_$(tol)"
        dir = joinpath(root,name)
        mkdir(dir)
        try
            Experiment.main(["run",dir,"eulerian",string(nz),string(tol),string(mode),"0.03",
                             string(budget),"28800","50","0",string(target)])
            p = Experiment.restore(dir)
            st = p.st
            st.time == target || error("Stopped at $(st.time) before common target $target")
            s = surfaces(st,p.cfg)
            E = energy_snapshot(st,p.cfg;ext_halo=p.bc.ext_halo)
            Experiment.append_row(joinpath(root,"study.csv"),(;case=name,nz,mode,rtol=tol,
                step=st.step,time_s=st.time,rho_c=st.rho[1],T_c=st.T[1],xH2=st.x_chem[2,1],
                total_energy=E.E_tot,s.R_hydrostatic,s.R_surface,s.M_surface))
        catch err
            err isa InterruptException && rethrow()
            push!(failed,name)
            Experiment.atomic(joinpath(dir,"error.txt"),sprint(showerror,err,catch_backtrace()))
            @warn "Study case failed" name err
        end
    end
    isempty(failed) || error("Incomplete cases $failed")
end
if abspath(PROGRAM_FILE) == @__FILE__
    study(abspath(ARGS[1]),parse(Float64,ARGS[2]),parse(Int,ARGS[3]))
end
