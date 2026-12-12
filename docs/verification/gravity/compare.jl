# Compare two matched refine directories. Check that only the work flag changed.
include(joinpath(@__DIR__,"../../../scripts/refine.jl"))
using Titan.StellarDiagnostics: sound_speed

function compare_gravity(original,corrected,out)
    ispath(out) && error("Use a new output path")
    readmeta(root) = TOML.parsefile(joinpath(root,"refinement.toml"))
    a,b = readmeta(original),readmeta(corrected)
    @assert !pop!(a,"compatible_gravity_work") && pop!(b,"compatible_gravity_work") && a==b
    rows = NamedTuple[]
    for n in (1,2,4)
        function checked(root)
            path = joinpath(root,"steps_$n")
            check_history(joinpath(path,"solver.csv"),n,a["span_s"]/n)
            saved = Experiment.restore(path)
            @assert saved.st.time == a["start_s"] + a["span_s"]
            saved,interval_budget(joinpath(path,"conservation.csv"),n)
        end
        p,old = checked(original)
        q,new = checked(corrected)
        d = Titan.Config.config_to_dict(p.cfg)
        @assert !d["hydro"]["compatible_gravity_work"]
        d["hydro"]["compatible_gravity_work"] = true
        @assert Titan.Config.config_from_dict(d) == q.cfg
        @assert Experiment.boundary_dict(p.bc) == Experiment.boundary_dict(q.bc)
        s,t = surfaces(p.st,p.cfg),surfaces(q.st,q.cfg)
        j = min(s.j_hydrostatic,t.j_hydrostatic)
        drift = maximum((abs(q.st.u[k]-p.st.u[k])/sound_speed(p.st,p.cfg,k-1)
                         for k in 2:j);init=0.0)
        push!(rows,(;n,old_imbalance=old.imbalance,new_imbalance=new.imbalance,
            old_relative=old.relative_to_largest_term,new_relative=new.relative_to_largest_term,
            old_core_face=s.j_hydrostatic,new_core_face=t.j_hydrostatic,
            max_core_delta_u_over_cs=drift,
            zone_max_T=argmax(abs.(q.st.T ./ p.st.T .- 1)),
            zone_max_rho=argmax(abs.(q.st.rho ./ p.st.rho .- 1)),
            face_max_u=argmax(abs.(q.st.u .- p.st.u)),profile_changes(q.st,p.st)...))
    end
    foreach(row->Experiment.append_row(out,row),rows)
end
compare_gravity(ARGS...)
