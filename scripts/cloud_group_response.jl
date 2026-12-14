# Offline sensitivity of accepted energy rows to one diagonal correction.
# No trial state is saved. Rebuild the stage-local residual with the same
# history after perturbing only the non-IR thermalized radiation energies.
include("refine_cloud_step.jl")
include("verified_cloud.jl")
using Titan.Residuals: idx_E
using Titan.Trbdf2: compute_scales
using Titan.MeshMotion: zone_volume, is_spherical
using Titan.Constants: C_LIGHT

function group_response(st,old,cfg,bc,L,h,theta)
    before = _line_snapshot(st,old,cfg,bc,L,h,theta,nothing)
    thermal = compute_scales(st,cfg;dt=h).rad_therm
    trial = copy(st)
    for k in 1:st.nz
        thermal[k] || continue
        volume = zone_volume(st.r[k],st.r[k+1],true)
        for g in 2:L.ng
            i = (k-1)*L.neqn+idx_E(L,g)
            slope = volume/h+theta*before[:dm][k]*(C_LIGHT*before[:kap_E][g,k])
            slope > 0 && isfinite(slope) || error("Invalid slope")
            root = st.E[g,k]-before[:residual][i]/slope
            root >= 0 && (trial.E[g,k] = root)
        end
    end
    after = _line_snapshot(trial,old,cfg,bc,L,h,theta,nothing)
    compute_scales(trial,cfg;dt=h).rad_therm == thermal || error("Thermal selection changed")
    all(isfinite,after[:residual]) || error("Nonfinite response")
    function record(k,g)
        i = (k-1)*L.neqn+idx_E(L,g)
        j = (k-1)*L.neqn+L.it
        (;shell=k,group=g,thermal=thermal[k],energy=st.E[g,k],updated=trial.E[g,k],
          original=before[:residual][i],repeated=after[:residual][i],
          material_delta=after[:residual][j]-before[:residual][j])
    end
    [record(k,g) for k in 1:st.nz for g in 1:L.ng]
end

function response(lit,root,pin,trace,out,steps)
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.mesh.mode==:eulerian && is_spherical(cfg.mesh) || error("Need fixed spherical grid")
    replay_tables(lit,cfg)
    mkdir(out)
    for step in steps
        a = archived_cloud_state(root,cfg,step-1)
        b = archived_cloud_state(root,cfg,step)
        mid,c = Titan.load_checkpoint(joinpath(trace,string(step),"tr-stage-only.h5"))
        cfg==c && a.r==mid.r==b.r || error("Changed model or grid")
        L = Experiment.check_layout(a,cfg)
        old_n = build_old_stage(a,cfg)
        old_s = combine_bdf2_old(a,mid,cfg;bc,old_n)
        for (name,s,old,h,theta) in (("tr",mid,old_n,GAMMA*b.dt,0.5),("bdf",b,old_s,C2*b.dt,1.))
            data = group_response(s,old,cfg,bc,L,h,theta)
            open(joinpath(out,"$step-$name.csv"),"w") do io
                println(io,join(keys(first(data)),','))
                for row in data
                    println(io,join(values(row),','))
                end
            end
        end
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    response(ARGS[1:5]...,parse.(Int,ARGS[6:end]))
end
