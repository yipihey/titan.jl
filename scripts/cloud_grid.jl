# Read-only fixed grid check. The radius and cumulative mass fields live
# on faces, while density is the mean inside the corresponding shell.
# julia --project=. scripts/cloud_grid.jl RUN LAST_STEP NEW_DIRECTORY
using Titan
using Printf: @sprintf
include("experiment.jl")

function grid_profile(r)
    width = diff(r)
    [(;shell=i,inner_cm=r[i],outer_cm=r[i+1],width_cm=width[i],
        width_ratio=i==1 ? missing : width[i]/width[i-1]) for i in eachindex(width)]
end

function origin_record(s,volumes)
    iszero(first(s.r)) || error("Hole or offset at step $(s.step)")
    all(>(0),diff(s.m)) || error("Non-increasing enclosed mass at step $(s.step)")
    # Independently integrate density outwards from zero. Compare to
    # each stored m, including any contribution from a drifting inner mass.
    masses = cumsum(volumes .* s.rho)
    errors = Float64.((s.m[2:end] .- masses) ./ masses)
    i = argmax(abs.(errors))
    row = (;step=s.step,time_s=s.time,r0_cm=s.r[1],m0_g=s.m[1],u0_cm_s=s.u[1],
           first_g=Float64(first(masses)),first_rel=first(errors),
           outer_g=Float64(last(masses)),outer_rel=last(errors),worst_shell=i,worst_rel=errors[i])
    all(isfinite,values(row)) || error("Nonfinite grid diagnostic")
    row
end

function audit_grid(root,last,out)
    latest,cfg,_ = Experiment.restore(root)
    cfg.mesh.geometry==:spherical && cfg.mesh.regular_centre && iszero(cfg.mesh.inner_mass) &&
        cfg.mesh.mode==:eulerian && !cfg.hydro.hydrostatic || error("Expected a fixed cloud from zero")
    0 <= last <= latest.step || error("Expected a committed step")
    Experiment.check_layout(latest,cfg)
    r = latest.r
    # Integrate exact cubes of the stored radii at extended precision
    # independently of the solver's factored volume formula.
    volumes = 4*big(π)/3 .* diff(BigFloat.(r).^3)
    records = map(0:last) do step
        file = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        s,c = load_checkpoint(file)
        c==cfg && s.step==step && isequal(s.r,r) || error("Grid or configuration change at $step")
        Experiment.check_layout(s,c)
        origin_record(s,volumes)
    end
    mkdir(out)
    for (name,rows) in (("grid",grid_profile(r)),("origin",records))
        for row in rows
            Experiment.append_row(joinpath(out,name*".csv"),row)
        end
    end
    println((;root,checkpoints=length(records),max_mass_error=maximum(a->abs(a.worst_rel),records),
             max_first_error=maximum(a->abs(a.first_rel),records),
             max_inner_mass=maximum(a->abs(a.m0_g),records),max_inner_speed=maximum(a->abs(a.u0_cm_s),records)))
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==3 || error("Expected RUN LAST_STEP NEW_DIRECTORY")
    audit_grid(ARGS[1],parse(Int,ARGS[2]),ARGS[3])
end
