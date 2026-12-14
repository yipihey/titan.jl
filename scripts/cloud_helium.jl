# Measure the atomic sources at archived endpoints and on an independent
# trial. The trial trajectory is never used as a restart here.
include("cloud_saved_stages.jl")
using Titan.Residuals: _resid_ws
using Titan.PrimordialNet: I_HEP, I_HEPP, I_HP

function ion_sample(io,st,cfg,bc,L)
    old=build_old_stage(st,cfg)
    sink=_line_snapshot(st,old,cfg,bc,L,st.dt,1.,nothing)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    st.x_chem==w.xθ && st.T==w.Tθ && st.rho==w.dθ && sink[:dm]==w.dmθ ||
        error("Stage inputs changed")
    for k in 1:st.nz
        c=w.cr_trips[k]
        # AtomSolve feeds only ground-state He II to He I recombination.
        n1 = hasfield(typeof(c.He2),:n_lev) ? c.He2.n_lev[1] : c.He2.n_sh[1]
        nHe = w.dθ[k] * w.Y_z[k] / Titan.Constants.M_HE
        rec=(st.step,k,st.dt,w.dθ[k],w.Tθ[k],w.xθ[I_HP,k],w.xθ[I_HEP,k],w.xθ[I_HEPP,k],
             c.He1.S_eff,c.He1.α_eff_ne,c.He2.S_eff,c.He2.α_eff_ne,w.dx_dt[I_HEP,k],w.dx_dt[I_HEPP,k],n1/nHe)
        all(isfinite,rec) || error("Invalid ionization diagnostic")
        println(io,join(rec,','))
    end
end

function scan_ions(lit,root,pin,output,first,last,trial=nothing)
    ispath(output) && error("Expected new CSV")
    stop=isnothing(trial) ? last : first
    verify_cloud_inputs(root,pin,first,stop)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    start=archived_cloud_state(root,cfg,first)
    L=Experiment.check_layout(start,cfg)
    last>=first>0 && cfg.mesh.mode==:eulerian && L.ns==6 || error("Expected six-species fixed grid")
    open(output,"w") do io
        println(io,"step,k,dt,rho,T,Hplus,Heplus,Hepp,S1,A1,S2,A2,dx1,dx2,Heplus_1s")
        prev=start
        for k in first:last
            st=if isnothing(trial)
                archived_cloud_state(root,cfg,k)
            else
                t,c=Titan.load_checkpoint(joinpath(trial,"trial-$k.h5"))
                c==cfg && k==t.step || error("Wrong trial")
                t
            end
            st.r==start.r || error("Grid changed")
            if k==first
                isequal(st,start) || error("Inexact anchor")
            else
                Titan.State.clock_after(prev.time,prev.time_lo,st.dt)==(st.time,st.time_lo) ||
                    error("Broken trajectory")
            end
            ion_sample(io,st,cfg,bc,L)
            prev=st
        end
    end
    verify_cloud_inputs(root,pin,first,stop)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (6,7) || error("Expected TABLES RUN PIN CSV FIRST LAST [TRIAL]")
    scan_ions(ARGS[1:4]...,parse.(Int,ARGS[5:6])...,ARGS[7:end]...)
end
