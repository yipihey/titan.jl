include(abspath("scripts/graded_line_interval.jl"))
using Titan.StellarDiagnostics: surfaces
replay_tables(ARGS[3], ARGS[1])

function sample(label,path)
    s,c = load_checkpoint(path)
    q = surfaces(s,c)
    # Report inward motion at the selected face and the strongest infall
    # in the detector's six exterior faces for density-only detections.
    j = q.j_surface
    mach(i) = -s.u[i] / min(sound_speed(s,c,i-1),sound_speed(s,c,i))
    near = j>1 ? maximum(mach,j+1:min(j+6,s.nz)) : NaN
    println(join((label,s.step,s.time,s.time_lo,s.rho[1],s.T[1],s.x_chem[2,1],
        q.has_protostar,q.R_accretion_shock,q.j_hydrostatic,j,q.M_surface,
        q.R_surface,j>1 ? s.u[j] : NaN,j>1 ? mach(j) : NaN,near),','))
end

println("label,step,time,time_lo,rho,T,xH2,formed,shock_Rsun,core_face,surface_face,M_Msun,R_Rsun,u_cms,infall_Mach,near_max_infall_Mach")
# Use archived reference samples up to the last pre-cap checkpoint.
trial = sort([parse(Int,m[1]) for file in readdir(ARGS[2])
              for m in (match(r"^step-(\d+)\.h5$",file),) if m !== nothing])
@assert trial == collect(first(trial):last(trial))
control,_ = load_checkpoint(joinpath(ARGS[2],"control.h5"))
for step in parse(Int,ARGS[4]):control.step-1
    sample("reference",joinpath(ARGS[1],"ck",@sprintf("ck_%09d.h5",step)))
end
sample("reference",joinpath(ARGS[2],"control.h5"))
for step in trial
    sample("trial",joinpath(ARGS[2],"step-$step.h5"))
end
