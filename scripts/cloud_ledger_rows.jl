# Decompose accepted energy increments. Reconstruct the TR quadrature
# point from an exactly replayed stage. No new nonlinear solve.
include("cloud_ir_stages.jl")
using Titan.Residuals: compute_scales, idx_E
using Titan.Gravity: potential_jump, outer_specific_energy
using Titan.EnergyLedger: _energy_components
using Titan.Constants: G_NEWTON
using Titan.MeshMotion: zone_volume

# At fixed radii the exact self energy is bilinear in the nodal
# weights and enclosed masses. Evaluate its quadratic part on a change
# of state. The fixed halo contributes only a linear term.
function self_quadratic(a,b)
    a.r==b.r && iszero(first(a.r)) || error("Expected fixed radii from zero")
    result = 0.
    for k in 1:a.nz
        dm = (b.rho[k]-a.rho[k])*zone_volume(a.r[k],a.r[k+1],true)
        ratio(j) = j==1 ? 0. : (b.m[j]-a.m[j])/a.r[j]
        result -= (G_NEWTON/2)*dm*(ratio(k)+ratio(k+1))
    end
    result
end

# Difference high and low parts along the same ray before summing.
# On the fixed mesh the bath is constant and cancels exactly.
function ray_change(a,b)
    grid = Titan.TimeRays.disk(a.r)
    delta = zeros(a.nz)
    idx = 0
    for j in 1:a.nz, k in j:a.nz
        idx += 1
        diff(d) = b.ir_history[idx,d]-a.ir_history[idx,d]
        delta[k] += grid.area[j]*grid.length[idx]*((diff(1)+diff(3))+(diff(2)+diff(4)))
    end
    delta
end

function ledger_stage(st,old,cfg,bc,L,dt,θ,weight)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,θ,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    n = st.nz
    w.En==st.E && w.rθ==st.r && w.ur==w.uθ || error("Need a fixed sphere")
    # This snapshot has no held H2 loss. Include its signed time
    # integral separately in the interval total. Continuum rows have
    # no dependence on held line populations in this configuration.
    !haskey(sink,:h2_loss) || error("Unexpected H2 field")
    rows = sink[:residual]
    therm = compute_scales(st,cfg;dt).rad_therm
    continuum = zeros(L.ng,n)
    stored = similar(continuum)
    gas = zeros(n)
    gas_storage = zeros(n)
    mass_row = zeros(n)
    matter = momentum = gravity = internal = 0.
    for k in 1:n
        off = (k-1)*L.neqn
        for g in 1:L.ng
            continuum[g,k] = (weight*dt)*rows[off+idx_E(L,g)]
            stored[g,k] = if hasproperty(st,:E_lo) && g<=size(st.E_lo,1)
                weight*Titan.Residuals._ir_storage(w.En[g,k],w.E_lo[g,k],w.dVn[k],old,k,g)
            elseif g==1 && old.ir !== nothing && hasproperty(st,:ir_lo)
                weight*Titan.Residuals._ir_storage(w.En[g,k],w.ir_lo[k],w.dVn[k],old,k)
            else
                weight*(w.En[g,k]*w.dVn[k]-old.E_vol[g,k])
            end
        end
        # Undo the thermalized row combination before summing the
        # separate gas and radiation rows.
        gas[k] = weight*dt*rows[off+L.it] - (therm[k] ? sum(view(continuum,:,k)) : 0.)
        gas_storage[k] = weight * if hasproperty(w,:rho_lo)
            Titan.Residuals._internal_storage(w.dn[k],w.dVn[k],w.en[k],old.gas[k],w.rho_lo[k])
        elseif hasproperty(old,:gas)
            Titan.Residuals._internal_storage(w.dn[k],w.dVn[k],w.en[k],old.gas[k])
        else
            w.dmn[k]*w.en[k]-old.dm[k]*old.e_int[k]
        end
        mass_row[k] = weight*dt*rows[off+L.id]
        matter += gas[k]
        internal += gas_storage[k]
        if k>1
            momentum += weight*dt*w.uθ[k]*rows[off+L.iu]
            M = (w.dmθ[k]+w.dmθ[k-1])/2
            gravity += weight*dt*w.dmdt[k]*potential_jump(st.r,w.mθ,k,M,bc.ext_halo)
        end
    end
    specific = outer_specific_energy(st.r[n],st.r[n+1],w.mθ[n],w.mθ[n+1],w.dmθ[n],bc.ext_halo)
    boundary = weight*dt*w.dmdt[n+1]*specific
    # Copy workspace arrays before a subsequent residual reuses them.
    (;continuum,stored,matter,momentum,gravity,internal,boundary,
      gas,gas_storage,mass_row,therm,energy=copy(w.en),flux=copy(w.dmdt),
      mass=copy(sink[:dm]),cs=copy(sink[:cs]))
end

function interval_terms(a,s,b,cfg,bc,L)
    a.r==s.r==b.r || error("Grid changed")
    old = build_old_stage(a,cfg)
    mid = combine_bdf2_old(a,s,cfg;bc,old_n=old)
    t = ledger_stage(s,old,cfg,bc,L,GAMMA*b.dt,0.5,1+B_BDF)
    u = ledger_stage(b,mid,cfg,bc,L,C2*b.dt,1.,1.)
    start,stop = (_energy_components(state,cfg,bc.ext_halo) for state in (a,b))
    delta(key) = Float64(getproperty(stop,key)-getproperty(start,key))
    ray = ray_change(a,b)
    # The first (midpoint) quadrature is exact for a quadratic.
    # Expand the BDF history about b, where its powers are evaluated.
    temporal = B_BDF*self_quadratic(a,b)-(1+B_BDF)*self_quadratic(s,b)
    (;old,t,u,delta,ray,temporal)
end

function audit_ledger(lit,root,pin,stages,out,steps)
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    last,cfg,bc = Experiment.restore(root)
    cfg.hydro.compatible_gravity_work && cfg.mesh.mode==:eulerian &&
        bc.outer_kind==:inflow && cfg.hydro.gravity==:newtonian || error("Expected Run 56 gravity")
    L = Experiment.check_layout(last,cfg)
    replay_tables(lit,cfg)
    mkdir(out)
    for step in steps
        a = archived_cloud_state(root,cfg,step-1)
        b = archived_cloud_state(root,cfg,step)
        dir = joinpath(stages,string(step))
        s,c = load_checkpoint(joinpath(dir,"tr-stage-only.h5"))
        copied,d = load_checkpoint(joinpath(dir,"bins-1.h5"))
        c==d==cfg && a.r==s.r==b.r && isequal(copied,b) || error("Not an exact replay")
        (;old,t,u,delta,ray,temporal) = interval_terms(a,s,b,cfg,bc,L)
        # Same local energy scale as the H₂ coupling check, at the
        # quadrature point of each stage. No held line field is needed.
        for k in 1:b.nz
            Experiment.append_row(joinpath(out,"acoustic.csv"),
                (;step,k,tr_mass=t.mass[k],tr_cs=t.cs[k],bdf_mass=u.mass[k],bdf_cs=u.cs[k]))
        end
        for k in 1:b.nz, g in 1:L.ng
            V = old.dV[k]
            E = b.E[g,k]
            change = V*group_change(a,b,k,g)
            # The physical endpoint difference is measured before
            # multiplying by the volume. Compare with storage in rows.
            row = (;step,k,g,V,E,spacing=V*eps(E),change,angular=g==1 ? ray[k] : missing,
                tr=t.continuum[g,k],bdf=u.continuum[g,k],
                tr_storage=t.stored[g,k],bdf_storage=u.stored[g,k])
            Experiment.append_row(joinpath(out,"cells.csv"),row)
        end
        total(k) = getproperty(t,k)+getproperty(u,k)
        row = (;step,dt=b.dt,gas_row=total(:matter),momentum=total(:momentum),
            gravity=total(:gravity),gravity_boundary=total(:boundary),temporal,
            gas_storage=total(:internal),dgas=delta(:E_int),dgrav=delta(:E_grav),
            dkin=delta(:E_kin),dturb=delta(:E_turb),drad=delta(:E_rad))
        Experiment.append_row(joinpath(out,"parts.csv"),row)
    end
    verify_cloud_inputs(root,pin,inputs)
end

ir_tail(state,k) = hasproperty(state,:ir_lo) ? state.ir_lo[k] : 0.
function group_change(a,b,k,g)
    delta = b.E[g,k]-a.E[g,k]
    if hasproperty(a,:E_lo) && g<=size(a.E_lo,1)
        return delta + (b.E_lo[g,k]-a.E_lo[g,k])
    end
    g==1 ? delta + (ir_tail(b,k)-ir_tail(a,k)) : delta
end
ir_change(a,b,k) = group_change(a,b,k,1)

if abspath(PROGRAM_FILE)==(@__FILE__)
    audit_ledger(ARGS[1:5]...,parse.(Int,ARGS[6:end]))
end
