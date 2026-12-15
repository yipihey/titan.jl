# Reconstruct the energy deposited by artificial viscosity and the
# corresponding kinetic work using the original fixed-grid operator.
include("cloud_velocity.jl")
include("replay_tables.jl")

function viscosity_history(tables,root,pin,out,first,last)
    replay_tables(tables,root)
    trial_replay(root,pin,out,first:last,1;ir_snapshot=true) do s,cfg,bc,L,sink
        w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
        cfg.mesh.geometry === :spherical && !cfg.hydro.hydrostatic &&
            bc.outer_kind === :inflow && iszero(s.r[1]) && iszero(w.Aθ[1]) && iszero(w.dmdt[1]) &&
            w.rθ == s.r && w.uθ == s.u && w.dmn == sink[:dm] ||
            error("Expected fixed spherical inflow and zero time increments")
        a = sink[:momentum]
        s.nz>1 && all(diff(s.r).>0) || error("Invalid grid")
        # The boundary unknowns can have finite Newton residuals.
        # Preserve them and measure their effect at zero area.
        Experiment.append_row(joinpath(out,"origin.csv"),
            (;step=s.step,r=s.r[1],u=s.u[1],m=s.m[1],mass_flux=w.dmdt[1],
              stress=w.qf_av[1],heat=-w.av_heat[1],first_mass=w.dmn[1],first_cs=w.csθ[1]))
        for k in 1:s.nz
            # The prescribed outer velocity has no momentum equation.
            # Positive work there means energy supplied by the boundary.
            outer = k==s.nz
            power = outer ? -w.qf_av[k]*w.Aθ[k+1]*s.u[k+1] : 0.0
            mass = outer ? 0.0 : 0.5*(w.dmn[k]+w.dmn[k+1])
            work = outer ? 0.0 : s.u[k+1]*mass*a.viscosity[k]
            row = (;step=s.step,zone=k,r=s.r[k+1],u=s.u[k+1],rho=s.rho[k],cs=w.csθ[k],
                   mass=w.dmn[k],pressure=w.pθ[k]+w.Ptθ[k],stress=w.qf_av[k],
                   heat=-w.av_heat[k],work,power)
            all(isfinite,values(row)) || error("Nonfinite viscosity at step $(s.step) zone $k")
            Experiment.append_row(joinpath(out,"shells.csv"),row)
        end
    end
    verify_cloud_inputs(root,pin,first,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected TABLES RUN PIN NEW_DIR FIRST LAST")
    viscosity_history(ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
end
