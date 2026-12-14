# Recover the radiation momentum budget at the actual two solve points.
include("refine_cloud_step.jl")
include("verified_cloud.jl")
using Titan.Constants: C_LIGHT
using Titan.Residuals: idx_F, vefq, _ir_coefficients!

function ir_forces(st,old,cfg,bc,L,dt,θ,faces)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,θ,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    χ,emit = similar(st.rho),similar(st.rho)
    _ir_coefficients!(χ,emit,w,bc,sink[:ir_bath],true)
    history = similar(st.ir_history)
    Titan.TimeRays.endpoint!(history,old.ir,sink[:ir_trial],θ)
    history == st.ir_history || error("Angular history did not reproduce")
    map(faces) do k
        j = k+1
        A = face_area(w.rθ[j],true)
        avg(x) = (x[k]+x[j])/2
        mass = avg(w.dmθ)
        qs = vefq(w.f_edd[1,k],w.f_edd[1,j],w.rθ[k],w.rθ[j],w.rθ[j+1],true)
        # Keep the operation order of the solver's first moment row.
        left = w.f_edd[1,k]*w.Eθ[1,k]/qs
        right = qs*w.f_edd[1,j]*w.Eθ[1,j]
        gradient = A*(left-right)/mass
        # Time term from the usual first moment equation for this group,
        # which is replaced by the angular power constraint in Run 56.
        inertia = (avg(w.dmn)*st.F[1,j]/avg(st.rho) - avg(old.dm)*old.F[1,j]/avg(old.rho)) /
                  (C_LIGHT^2*dt*mass)
        comoving = w.Fθ[1,j]
        opacity = w.chi_mom[1,j]
        force = opacity*comoving/C_LIGHT
        lab = sink[:ir_power_c][j]*C_LIGHT/A
        residual = sink[:residual][k*L.neqn+idx_F(L,1)]*C_LIGHT/A
        # In the opaque limit, the incident intensity on each side
        # approaches the respective constant source function. Integrating
        # the opposite hemispheres gives a factor one quarter.
        jump = C_LIGHT*(emit[k]/χ[k]-emit[j]/χ[j])/4
        τ(i) = (w.rθ[i+1]-w.rθ[i])*χ[i]
        a = sink[:momentum]
        row = (;face=k,dt,theta=θ,gravity=a.gravity[k],pressure_gas_turb=a.pressure[k],
               all_radiation=a.radiation[k],force,gradient,inertia,comoving,opacity,lab,
               residual,jump,tau_left=τ(k),tau_right=τ(j),mass,u=w.uθ[j])
        all(isfinite,values(row)) || error("Nonfinite stage budget")
        row
    end
end

function radiation_stages(lit,root,pin,stages,out,steps)
    verify_cloud_inputs(root,pin,sort!(unique(vcat(steps.-1,steps))))
    ref,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(ref,cfg)
    cfg.radiation.transient_ir && cfg.mesh.mode==:eulerian && cfg.mesh.regular_centre &&
        L.ng==6 || error("Expected transient IR in a fixed sphere")
    replay_tables(lit,cfg)
    ispath(out) && error("Output exists")
    for step in steps
        before = archived_cloud_state(root,cfg,step-1)
        after = archived_cloud_state(root,cfg,step)
        path = joinpath(stages,string(step))
        stage,c = load_checkpoint(joinpath(path,"tr-stage-only.h5"))
        copy_after,d = load_checkpoint(joinpath(path,"bins-1.h5"))
        c==d==cfg && isequal(after,copy_after) && before.r==stage.r==after.r ||
            error("Invalid stage pair")
        old_n = build_old_stage(before,cfg)
        old_s = combine_bdf2_old(before,stage,cfg;bc,old_n)
        for (point,s,old,part,θ) in ((:tr,stage,old_n,GAMMA,0.5),(:bdf,after,old_s,C2,1.))
            for data in ir_forces(s,old,cfg,bc,L,part*after.dt,θ,1:24)
                Experiment.append_row(out,(;step,point,data...))
            end
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    radiation_stages(ARGS[1:5]...,parse.(Int,ARGS[6:end]))
end
