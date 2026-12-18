# Recover the radiation momentum budget at the actual two solve points.
include("refine_cloud_step.jl")
include("verified_cloud.jl")
using Titan.Constants: C_LIGHT
using Titan.Residuals: idx_F, vefq, _ir_coefficients!

function ir_forces(st,old,cfg,bc,L,dt,θ,faces;moment_comparison=false,observe_rays=nothing)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,θ,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    χ,emit = similar(st.rho),similar(st.rho)
    _ir_coefficients!(χ,emit,w,bc,sink[:ir_bath],true)
    history = similar(st.ir_history)
    Titan.TimeRays.endpoint!(history,old.ir,sink[:ir_trial],θ)
    history == st.ir_history || error("Angular history did not reproduce")
    isnothing(observe_rays) || observe_rays(sink,χ,emit)
    if moment_comparison
        cfg.mesh.mode==:eulerian && w.uθ==w.ur && bc.rad_outer==:cmb || error("Need fixed CMB sphere")
        T = bc.T_rad_outer>=0 ? bc.T_rad_outer : cfg.radiation.t_cmb
        frac = Titan.MultigroupRad.planck_dB_group_fracs!(zeros(L.ng),T,L.ng,cfg.radiation.edges_ev)
        edge = (4/3)*Titan.Constants.A_RAD*T^4*frac[1] - (4/3)*sink[:ir_bath]
        rays = Titan.TimeRays.field(old.ir.grid.disk,old.ir.old)
        previous = Titan.TimeRays.moments!(rays,old.ir.grid.disk)
        if haskey(sink,:ir_shift)
            # Reintegrate the actual trial half chords. Their
            # extrapolation to the saved history was checked above.
            field = Titan.TimeRays.field(old.ir.grid.disk,sink[:ir_trial])
            projected = Titan.TimeRays.moments!(field,old.ir.grid.disk)
            factors = Titan.TimeRays.factors!(similar(projected),old.ir.grid,field,sink[:ir_bath])
        end
        mismatch = zeros(st.nz+1)
        first(faces)==1 || error("Need contiguous faces from the centre")
    end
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
        if moment_comparison
            # The diagnostic lab power is from the angular sweep. It
            # need not equal the power transporting moment energy.
            # "residual" remains the assembled row multiplied by c/A.
            depth(i) = w.dθ[i]*w.chi_m[1,i]*(w.rθ[i+1]-w.rθ[i])
            pair = (depth(k)+depth(j))/2
            weight = Titan.MultigroupRad.flux_tie_weight(pair,cfg.radiation.flux_tie_lo,
                                                        cfg.radiation.flux_tie_hi)
            angular = sink[:ir_excess][k] + sink[:ir_bath]
            # Subtract the two finite-volume energy equations. Each term
            # below is in erg/cm³ after division by the storage plus loss
            # coefficient. Keep the measured angular and moment energies.
            u = w.uθ[j]
            energy = Titan.Residuals._radiation_face_energy(view(w.Eθ,1,:),w.rθ,w.rcθ,u,j,st.nz)
            thin = Titan.Residuals._thin_work_pressure(w.f_edd[1,k],w.f_edd[1,j],
                    w.rcθ[k],w.rθ[j],w.rcθ[j],energy)
            pressure = Titan.Residuals._work_pressure(left,right,w.dmθ[k],w.dmθ[j],thin,weight)
            transported = comoving+u*(energy+pressure+edge)
            mismatch[j] = A*(lab-transported)
            loss = 1/(θ*dt)+C_LIGHT*χ[k]
            carry = ((old.E[1,k]-sink[:ir_bath])-previous[k])/(θ*dt*loss)
            leakage = (mismatch[j]-mismatch[k])/(w.dVθ[k]*loss)
            equation = sink[:residual][(k-1)*L.neqn+Titan.Residuals.idx_E(L,1)]/(w.dVθ[k]*loss)
            row = (;row...,pair,weight,angular,moment=w.Eθ[1,k],moment_error=force-gradient+inertia,
                    transported,carry,leakage,equation)
            if haskey(sink,:ir_shift)
                row = (;row...,shift=sink[:ir_shift][k],stored=projected[k]+sink[:ir_bath],
                       f_history=factors[k],f_solve=w.f_edd[1,k])
            end
        end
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
