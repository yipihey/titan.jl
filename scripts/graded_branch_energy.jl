# Offline fixed-volume storage audit. Recompute each shell's contribution
# with high precision after the solver's Float64 EOS and geometry evaluation.
include("graded_reference.jl")
using Titan.Constants: G_NEWTON
using Titan.Gravity: halo_potential
using Titan.Residuals: build_old_stage
using Printf: @sprintf

function shell_energies(st,cfg,halo)
    old = build_old_stage(st,cfg)
    cols = state_lyman_cols(st,cfg)
    function potential(j)
        gas = j==1 ? BigFloat(0) : -BigFloat(G_NEWTON)*st.m[j]/st.r[j]
        halo===nothing ? gas : gas+halo_potential(halo,st.r[j])
    end
    map(1:st.nz) do k
        volume = BigFloat(old.dV[k])
        mass = volume*(BigFloat(st.rho[k])+Titan.State.density_tail(st,k))
        # Each zone contributes half of its own mass to each face.
        kinetic = mass*(BigFloat(st.u[k])^2+BigFloat(st.u[k+1])^2)/4
        turbulent = mass*(BigFloat(st.w[k])^2+BigFloat(st.w[k+1])^2)/2
        gravity = mass*(potential(k)+potential(k+1))/2
        radiation = volume*(sum(BigFloat,view(st.E,:,k))+sum(BigFloat,view(st.E_lo,:,k);init=BigFloat(0)))
        # Restore the neutral reference separately before differencing.
        # The offset may vary with composition and must never be dropped.
        u,v = reference_energies(st,cfg,cols,k)(st.T[k])
        d = reference_composition(st,cfg,k).d
        offset = (BigFloat(d.nH_tot)+d.nD_tot)*E0_H/st.rho[k]
        (;mass,e=old.e_int[k],u,v,offset,kinetic,turbulent,gravity,radiation)
    end
end

function storage_audit(lit,root,out,first,last)
    replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.mesh.mode==:eulerian && cfg.convection.enabled && cfg.hydro.gravity==:newtonian &&
        0<=first<last<=latest.step || error("Expected a published graded cloud interval")
    mkdir(out)
    previous = nothing
    for step in first:last
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        sha = Experiment.digest(path)
        st,c = load_checkpoint(path)
        c==cfg && st.step==step && st.r==latest.r && st.r[1]==0 && sha==Experiment.digest(path) ||
            error("Unexpected checkpoint")
        current = shell_energies(st,cfg,bc.ext_halo)
        Experiment.append_row(joinpath(out,"checkpoints.csv"),(;step,sha))
        if previous!==nothing
            for (k,(a,b)) in enumerate(zip(previous,current))
                # Exact product difference with end mass and start specific energy.
                thermal = b.mass*(BigFloat(b.e)-a.e)
                mass_term = (b.mass-a.mass)*a.e
                change(key) = Float64(getproperty(b,key)-getproperty(a,key))
                row = (;step,k,T=st.T[k],e=b.e,mass=Float64(b.mass),
                       spacing=Float64(b.mass*eps(b.e)),thermal=Float64(thermal),
                       ordinary=Float64(b.mass*(BigFloat(b.u)-a.u)),
                       shifted=Float64(b.mass*(BigFloat(b.v)-a.v)),
                       offset=Float64(b.mass*(b.offset-a.offset)),
                       shift_spacing=Float64(b.mass*eps(b.v)),
                       mass_term=Float64(mass_term),kinetic=change(:kinetic),
                       turbulent=change(:turbulent),gravity=change(:gravity),radiation=change(:radiation))
                all(isfinite,values(row)) || error("Nonfinite storage increment")
                Experiment.append_row(joinpath(out,"shells.csv"),row)
            end
        end
        previous = current
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected TABLES ROOT OUT INITIAL LAST")
    setprecision(256) do
        storage_audit(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
    end
end
