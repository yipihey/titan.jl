# Read-only audit of a prospective accretion surface. Face k bounds
# shell k from above. StellarDiagnostics uses the array index j = k+1.
include("cloud_velocity.jl")
include("replay_tables.jl")
using Titan.Constants: M_SUN, R_SUN, YR_S, C_LIGHT
using Titan.Residuals: vefq
using Titan.PrimordialNet: I_H2
using Titan.StellarDiagnostics: surfaces

function surface_history(tables,root,pin,out,first,last,n; before=false)
    replay_tables(tables,root)
    found = false
    trial_replay(root,pin,out,first:last,n;ir_snapshot=true) do st,cfg,bc,L,sink
        surf = surfaces(st,cfg)
        w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        a = sink[:momentum]
        core = surf.j_hydrostatic-1
        edge = surf.j_surface-1
        shock = isfinite(surf.R_accretion_shock) ? edge+1 : 0
        acc = edge>0 ? min(edge+2,st.nz-1) : 0
        maximum((core,acc,shock)) <= n || error("Radial window too small")
        if surf.has_protostar && !found
            before && error("Unexpected protostar criterion at step $(st.step)")
            milestone,c = load_checkpoint(joinpath(root,"milestones","protostar_criterion.h5"))
            c==cfg && isequal(milestone,st) || error("Missing first crossing or changed milestone")
            found = true
        end
        if shock>0
            st.r[shock+1]/R_SUN==surf.R_accretion_shock || error("Shock index mismatch")
        end
        rates = [face_velocity_rate(st,cfg,L,sink,k) for k in 1:n]
        for (k,r) in enumerate(rates)
            # The angular group evolves lab-frame power. Its material
            # force uses the comoving flux. Compare with the stationary
            # radiation pressure gradient using the stored angular field.
            j = k+1
            total = 0.
            for g in 1:L.ng
                flux = w.Fθ[g,j]
                opacity = w.chi_mom[g,j]
                force = opacity*flux/C_LIGHT
                total += force
                f,h = w.f_edd[g,k],w.f_edd[g,j]
                q = vefq(f,h,st.r[k],st.r[j],st.r[j+1],true)
                gradient = face_area(st.r[j],true)*(f*w.Eθ[g,k]/q-q*h*w.Eθ[g,j])/r.dual_g
                tau = (st.rho[k]*w.chi_m[g,k]*(st.r[j]-st.r[k]) +
                       st.rho[j]*w.chi_m[g,j]*(st.r[j+1]-st.r[j]))/2
                fields = (;step=st.step,face=k,group=g,tau,opacity,flux,force,gradient)
                all(isfinite,values(fields)) || error("Invalid radiation diagnostic")
                Experiment.append_row(joinpath(out,"groups.csv"),fields)
            end
            total == a.radiation[k] || error("Radiation forces disagree")
            inward = -w.dmdt[k+1]*YR_S/M_SUN
            sound = w.csθ[k]
            data = (;r...,mass_sun=st.m[k+1]/M_SUN,rho=st.rho[k],T=st.T[k],
                    xH2=st.x_chem[I_H2,k],cs_inner=sound,cs_outer=w.csθ[k+1],
                    radiation=a.radiation[k],viscosity=a.viscosity[k],advection=a.advection[k],
                    inward_sun_yr=inward)
            all(isfinite,values(data)) || error("Invalid surface profile")
            Experiment.append_row(joinpath(out,"faces.csv"),data)
        end
        # Pressure includes turbulent pressure. Keep velocity evolution,
        # artificial viscosity and advection separate from static support.
        ratio(k) = abs((rates[k].pressure+rates[k].gravity+a.radiation[k])/rates[k].gravity)
        peak(f) = core==0 ? missing : maximum(f,1:core)
        row = (;step=st.step,time_s=st.time,time_lo_s=st.time_lo,dt_s=st.dt,
               rho=st.rho[1],T=st.T[1],xH2=st.x_chem[I_H2,1],core,edge,shock,acc,
               surf.M_hydrostatic,surf.R_hydrostatic,surf.M_surface,surf.R_surface,
               surf.Mdot_surface,flux_sun_yr=acc==0 ? missing : -w.dmdt[acc+1]*YR_S/M_SUN,
               core_sound_s=sum(diff(st.r)[1:core]./w.csθ[1:core]),
               max_force_rel=peak(ratio),max_acc_rel=peak(k->abs(rates[k].du_dt/rates[k].gravity)))
        Experiment.append_row(joinpath(out,"surface.csv"),row)
    end
    before || found || error("No first crossing")
    verify_cloud_inputs(root,pin,first,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    before = length(ARGS)==8 && last(ARGS)=="--unflagged"
    length(ARGS)==7 || before || error("Expected TABLES RUN PIN OUT FIRST LAST N [--unflagged]")
    surface_history(ARGS[1:4]...,parse.(Int,ARGS[5:7])...;before)
end
