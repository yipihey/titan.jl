# Isolate the first TR-BDF2 solve at the accepted duration. An exact
# comparison with an independent full replay is required before using
# the saved Newton scales to interpret an accepted momentum residual.
include("refine_cloud_step.jl")
include("verified_cloud.jl")
using Titan.Trbdf2: _solve_stage!

# The final nonlinear norm can come from the current iterate or a
# line-search trial. Keep those records distinct, including the gap
# to the returned norm. No change to the nonlinear solve is required.
function inspect_merit(out,k,tol,st,nk,L,result)
    nk.have_saved_band && isfinite(result.trueres) || return
    labels = ["radius","mass","momentum","density","thermal"]
    for g in 1:L.ng
        append!(labels,("E_$g","F_$g"))
    end
    append!(labels,["chem_$i" for i in 1:L.ns])
    append!(labels,["nuc_$i" for i in 1:L.ny])
    L.iw > 0 && push!(labels,"convection")
    length(labels) == L.neqn || error("Unsupported ordering")
    # ωm stores weight/scale. Multiplying by R0 can round differently
    # from the solver's (R0/scale)*weight. The trial uses the final
    # weights and the same trace weight as this solver's stage call.
    scale = nk.row_mer_saved
    weight = Titan.NewtonKrylov._row_weights(st,L,1e-8)
    start = abs.(nk.R0 .* nk.ωm)
    trial = map(eachindex(scale)) do i
        a = abs(nk.R_try[i])
        (scale[i]>0 ? a/scale[i] : a)*weight[i]
    end
    for (point,values,raw) in ((:initial,start,nk.R0),(:trial,trial,nk.R_try))
        all(isfinite,values) || continue
        for eq in eachindex(labels)
            indices = eq:L.neqn:nk.n
            i = indices[argmax(view(values,indices))]
            record = (;step=k,tol,point,eq,field=labels[eq],block=cld(i,L.neqn),
                      residual=raw[i],scale=scale[i],normalized=values[i],
                      masked=nk.floor_mask[i],result.trueres)
            Experiment.append_row(joinpath(out,"merit.csv"),record)
        end
    end
end

function midpoint_probe(tables,root,manifest,out,k,tolerances)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    1 <= k <= latest.step && cfg.mesh.mode == :eulerian && cfg.mesh.regular_centre &&
        !cfg.hydro.hydrostatic && cfg.convection.enabled && latest.nh2lev > 0 ||
        error("Expected a published step in a dynamic spectral cloud")
    verify_cloud_inputs(root,manifest,k-1,k)
    before,a = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",k-1)))
    after,b = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",k)))
    cfg == a == b && before.r == after.r && before.step == k-1 && after.step == k &&
        before.time < after.time == before.time + after.dt || error("Invalid reference")
    L = Experiment.check_layout(before,cfg)
    dt = GAMMA*after.dt
    requested = [cfg.solver.newton_tol;tolerances]
    all(>(0),requested) && all(<(0),diff(requested)) || error("Require decreasing tolerances")
    mkdir(out)
    for tol in requested
        trial = if tol == cfg.solver.newton_tol
            cfg
        else
            d = Titan.Config.config_to_dict(cfg)
            d["solver"]["newton_tol"] = tol
            Titan.Config.config_from_dict(d)
        end
        # The Eulerian first stage has no predictor or prescribed grid velocity.
        st = copy(before)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=trial.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,trial,lines)
        old = build_old_stage(before,trial)
        result = _solve_stage!(lines,st,old,nk,trial,bc,L,dt,0.5)
        info = (;step=k,dt_s=after.dt,tol,result.converged,result.niters,result.ncauchy,
                 result.dmax,result.trueres,gmres=nk.gmres_total)
        Experiment.append_row(joinpath(out,"solves.csv"),info)
        println(info)
        flush(stdout)
        inspect_merit(out,k,tol,st,nk,L,result)
        result.converged || continue
        m = convection_stage(st,old,trial,bc,L,dt,0.5).momentum
        # The second face is block two. Its velocity row has unit merit
        # weight. The saved band is from the last assembly and can be reused.
        i = L.neqn + L.iu
        nk.have_saved_band && !nk.floor_mask_saved[i] || error("Missing momentum scale")
        scale = nk.row_mer_saved[i]
        isfinite(scale) && scale > 0 || error("Invalid Jacobian row scale")
        normalized = abs(m.excess_accel)*m.eval_g/scale
        Experiment.append_row(joinpath(out,"momentum.csv"),
            (;step=k,tol,scale,normalized,reuses=nk.n_band_reuse,m...))
    end
    verify_cloud_inputs(root,manifest,k-1,k)
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)>=5 || error("Expected TABLES RUN PREFIX NEW_DIR STEP [TIGHTER_TOL ...]")
    midpoint_probe(Experiment.H2Inputs.load(ARGS[1]),ARGS[2:4]...,parse(Int,ARGS[5]),parse.(Float64,ARGS[6:end]))
end
