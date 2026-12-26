# Frozen control volume across the sonic region. Reuse verified stage fields.
include("graded_pair_replay.jl")
import Titan.Residuals as Hydro
using Titan.Gravity: add_gravity_work!, binding_quadratic

dual(m,j) = (m[j-1]+m[j])/2

# Independent evaluation of the kinetic correction to the internal energy
# equation for interior cells on a fixed grid (ResidualAssembly.jl, 6e).
function kinetic_work(w,old,k,h,θ)
    a,b = old.dm[k],w.dmn[k]
    u = w.uθ
    du2 = sum((w.un[j]-old.u[j])^2 for j in k:k+1)
    storage = ((1-2θ)*(a+b)/8+(θ^2-θ+0.5)*(b-a)/4)*du2
    function spread(j)
        up = w.dmdt[j]>=0 ? j-1 : j
        w.dmdt[j]*(u[up+1]-u[up])^2/8
    end
    transport = w.dm_z[k]*(u[k+1]-u[k])*(w.u_z[k]-(u[k]+u[k+1])/2)
    -(storage+h*(transport+spread(k+1)-spread(k)))
end

function layer_stage(st,old,cfg,bc,L,h,θ,field,cells,out)
    result = inspect_stage(st,old,cfg,bc,L,h,θ,field)
    s = result.snapshot
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    w.dmθ==s[:dm] && w.rθ==st.r && w.ur==w.uθ || error("Invalid fixed-grid stage")
    gravity = zeros(length(result.rows))
    add_gravity_work!(gravity,L,w.rθ,w.mθ,w.uθ,w.dmθ,w.dmdt,bc.ext_halo)
    factor = θ==0.5 ? 1+B_BDF : 1.
    for k in cells
        off = (k-1)*L.neqn
        mass = Hydro._mass_storage(w.dn[k],w.dVn[k],old.gas[k],w.rho_lo[k])
        energy = Hydro._internal_storage(w.dn[k],w.dVn[k],w.en[k],old.gas[k],w.rho_lo[k])
        exchange = sum(Hydro._group_exchange(w,old,g,k,θ,cfg.radiation.compensated_exchange)*w.dmθ[k]-
                       w.Λ_line[g,k]*w.dVθ[k] for g in 1:L.ng)
        ye,z2,_,_ = Hydro.comp_moments(cfg,view(w.Yθ,:,k))
        nu = Hydro.eps_nu(w.dθ[k],w.Tθ[k],ye,z2)*w.dmθ[k]
        heat(F) = h*(w.Aθ[k]*F[k]-w.Aθ[k+1]*F[k+1])
        mass_in,mass_out = h*w.dmdt[k],h*w.dmdt[k+1]
        source = (;adv=mass_in*w.e_face[k]-mass_out*w.e_face[k+1],
            pressure=heat(w.uθ)*w.pθ[k],viscous=-h*w.av_heat[k],
            kinetic=kinetic_work(w,old,k,h,θ),history=-old.kstar[k],
            gravity=-h*gravity[off+L.it]+(2θ-1)*binding_quadratic(k,w.rθ,w.mn,old.m,mass),
            convection=heat(w.F_conv),conduction=heat(w.F_cond),turbulent=h*w.Q_gas[k],
            continuum=h*exchange,line=-h*s[:h2_loss][k]*w.dVθ[k],
            nuclear=h*w.eps_n_z[k]*w.dmθ[k],neutrino=-h*nu)
        row = (;theta=θ,h,factor,k,mass,mass_in,mass_out,mass_row=h*result.rows[off+L.id],
               energy,source...,gas_row=result.data[k].gas_erg)
        all(isfinite,values(row)) || error("Invalid gas terms")
        Experiment.append_row(joinpath(out,"shells.csv"),row)
    end
    # Momentum lives on the dual volumes between adjacent shell centres.
    f = s[:momentum]
    for j in first(cells)+1:last(cells)
        change = dual(w.dmn,j)*w.un[j]-dual(old.dm,j)*old.u[j]
        impulse(a) = h*dual(w.dmθ,j)*a[j-1]
        row = (;theta=θ,h,factor,j,change,gravity=impulse(f.gravity),pressure=impulse(f.pressure),
               radiation=impulse(f.radiation),viscosity=impulse(f.viscosity),
               advection=impulse(f.advection),momentum_row=h*result.rows[(j-1)*L.neqn+L.iu])
        all(isfinite,values(row)) || error("Invalid momentum terms")
        Experiment.append_row(joinpath(out,"faces.csv"),row)
    end
end

function layer(lit,root,cache,out,lo,hi)
    (;before,stage,st,cfg,bc,L,old,bdf,fields) = checked_step(lit,root,cache)
    cells = parse(Int,lo):parse(Int,hi)
    1<first(cells)<last(cells)<st.nz && cfg.hydro.compatible_gravity_work &&
        !cfg.hydro.hydrostatic && cfg.microphysics.include_neutrinos && cfg.microphysics.include_nucnet &&
        cfg.convection.enabled && cfg.mesh.mode===:eulerian || error("Expected interior cloud cells")
    mkdir(out)
    layer_stage(stage,old,cfg,bc,L,GAMMA*st.dt,0.5,fields[1],cells,out)
    layer_stage(st,bdf,cfg,bc,L,C2*st.dt,1.,fields[2],cells,out)
    final = build_old_stage(st,cfg)
    for k in cells
        storage(state,history) = dual(history.dm,k)*state.u[k]
        row = (;step=st.step,k,st.dt,inner_cm=st.r[k],outer_cm=st.r[k+1],
               mass=Hydro._mass_storage(st.rho[k],final.dV[k],old.gas[k],st.rho_lo[k]),
               energy=Hydro._internal_storage(st.rho[k],final.dV[k],final.e_int[k],old.gas[k],st.rho_lo[k]),
               momentum=storage(st,final)-storage(before,old))
        Experiment.append_row(joinpath(out,"changes.csv"),row)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && layer(ARGS...)
