# Apply the unchanged surface diagnostic to matched-clock endpoints from
# refine_cloud_step.jl. Only the one-bin control has a saved milestone.
include("experiment.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
using Titan
using Titan.StellarDiagnostics: surfaces
using Titan.PrimordialNet: I_H2
using Titan.Constants: M_SUN

function surface_refinement(tables,root,pin,trial,out,step,bins)
    ispath(out) && error("Expected fresh output")
    first(bins)==1 && all(>(0),diff(bins)) || error("Start with the control")
    verify_cloud_inputs(root,pin,step-1,step)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    replay_tables(tables,cfg)
    ref = archived_cloud_state(root,cfg,step)
    start = archived_cloud_state(root,cfg,step-1)
    edge = surfaces(ref,cfg).j_surface
    edge>1 || error("Reference needs an accreting surface")
    for n in bins
        path = joinpath(trial,"bins-$n.h5")
        st,c = load_checkpoint(path)
        c==cfg && st.r==ref.r==start.r && st.time==ref.time && st.time_lo==ref.time_lo ||
            error("Configuration, radius or clock mismatch")
        accepted = st.step-start.step
        accepted>=n || error("Missing intervals")
        n==1 && !isequal(st,ref) && error("Inexact control")
        s = surfaces(st,cfg)
        row = (;step,bins=n,accepted,st.time,st.time_lo,rho=st.rho[1],T=st.T[1],
               xH2=st.x_chem[I_H2,1],s.has_protostar,core=s.j_hydrostatic-1,
               edge=s.j_surface-1,s.M_hydrostatic,s.M_surface,s.R_surface,
               s.R_accretion_shock,s.Mdot_surface,ref_face=edge-1,
               ref_face_mass=st.m[edge]/M_SUN,ref_face_velocity=st.u[edge])
        Experiment.append_row(out,row)
    end
    verify_cloud_inputs(root,pin,step-1,step)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=7 || error("Expected TABLES RUN PIN TRIAL OUT STEP BINS...")
    surface_refinement(ARGS[1:5]...,parse(Int,ARGS[6]),parse.(Int,ARGS[7:end]))
end
