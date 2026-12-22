# Account for the measured residual using the accepted gas and radiation
# equations. Rebuild storage and gravity terms without another nonlinear solve.
include("refine_cloud_step.jl")
using Titan.Residuals: eval_eos, state_lyman_cols, idx_E, _mass_storage, _internal_storage, _ir_storage
using Titan.Gravity: potential_jump, outer_specific_energy, binding_quadratic
using Titan.EnergyLedger: _energy_components

function stage_terms(st,old,cfg,bc,L,h,θ,weight,file)
    sink = _line_snapshot(st,old,cfg,bc,L,h,θ,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    n = st.nz
    w.En==st.E && w.rθ==st.r && w.ur==w.uθ || error("Need a fixed sphere")
    rows = reinterpret(Float64,read(file))
    length(rows)==L.neqn*(n+1) && all(isfinite,rows) || error("Invalid accepted rows")
    r,m = st.r,w.mθ
    grav = mom = 0.
    gas,rad,thermal,photons,spacing = ntuple(_->zeros(n),5)
    for k in 1:n
        off = (k-1)*L.neqn
        for g in 1:L.ng
            rad[k] += weight*h*rows[off+idx_E(L,g)]
            photons[k] += weight*(g<=size(st.E_lo,1) ?
                _ir_storage(w.En[g,k],w.E_lo[g,k],w.dVn[k],old,k,g) :
                w.En[g,k]*w.dVn[k]-old.E_vol[g,k])
        end
        # In thermalized shells the continuum rows are already in the
        # temperature equation. Remove them once to avoid double counting.
        gas[k] = weight*h*rows[off+L.it] - (sink[:rad_therm][k] ? rad[k] : 0.)
        thermal[k] = weight*_internal_storage(w.dn[k],w.dVn[k],w.en[k],old.gas[k],w.rho_lo[k])
        spacing[k] = w.dmn[k]*eps(w.en[k])
        if k>1
            M = (w.dmθ[k]+w.dmθ[k-1])/2
            grav += weight*h*w.dmdt[k]*potential_jump(r,m,k,M,bc.ext_halo)
            mom += weight*h*w.uθ[k]*rows[off+L.iu]
        end
        if θ==1
            dm = _mass_storage(w.dn[k],w.dVn[k],old.gas[k],w.rho_lo[k])
            grav -= weight*binding_quadratic(k,r,st.m,old.m,dm)
        end
    end
    ext = outer_specific_energy(r[n],r[n+1],m[n],m[n+1],w.dmθ[n],bc.ext_halo)
    grav -= weight*h*w.dmdt[n+1]*ext
    (;gas,rad,thermal,photons,spacing,grav,mom)
end

# Perturb a copy of the scalar EOS argument only. These are spacings of
# stored gas energy at fixed density and composition, not new solutions.
function energy_spacing(st,cfg,cols,k)
    H,He1,He2 = cols
    col(x) = x===nothing ? nothing : x[k]
    function energy(T)
        _,specific,_ = eval_eos(st.rho[k],T,cfg;Y_nuc=view(st.Y_nuc,:,k),
            x_chem=view(st.x_chem,:,k),E_g=view(st.E,:,k),dr=st.r[k+1]-st.r[k],
            N_col_H=col(H),N_col_He1=col(He1),N_col_He2=col(He2))
        specific
    end
    T = st.T[k]
    dm = st.rho[k]*Titan.MeshMotion.zone_volume(st.r[k],st.r[k+1],true)
    probe_spacing(energy,T,dm)
end

function probe_spacing(energy,T,dm)
    e = energy(T)
    # Sample a geometric sequence. Rounding can make this map
    # non-monotone, so this gives an upper bound on the first change.
    function probe(sign)
        count = 1
        while true
            trial = nextfloat(T,sign*count)
            jump = dm*(energy(trial)-e)
            isfinite(jump) && trial>0 || error("Invalid EOS probe")
            !iszero(jump) && return count,jump
            count = Base.checked_mul(count,2)
        end
    end
    nd,down = probe(-1)
    nu,up = probe(1)
    (;nd,down,nu,up,e)
end

function decompose(root,folder,out,cfg,bc,row;previous_interval=nothing)
    step,n,i = (parse(Int,row[key]) for key in ("step","bins","bin"))
    tag = (;step,bins=n,bin=i)
    stem = joinpath(folder,"$n-$i")
    function restore(name)
        st,c = load_checkpoint(stem*"-$name.h5")
        c==cfg || error("Configuration mismatch")
        st
    end
    a,s,b = map(restore,("start","tr-only","end"))
    predecessor = if i>1
        joinpath(folder,"$n-$(i-1)-end.h5")
    elseif previous_interval !== nothing
        joinpath(previous_interval,"bins-$n.h5")
    else
        joinpath(root,"ck",@sprintf("ck_%09d.h5",step-1))
    end
    isequal(a,first(load_checkpoint(predecessor))) || error("Broken replay sequence")
    if i==n
        path = n==1 ? joinpath(root,"ck",@sprintf("ck_%09d.h5",step)) : joinpath(folder,"bins-$n.h5")
        isequal(b,first(load_checkpoint(path))) || error("Wrong endpoint")
    end
    dt = parse(Float64,row["dt_used"])
    a.r==s.r==b.r && b.dt==dt && Titan.State.clock_after(refinement_clock(a)...,dt)==refinement_clock(b) ||
        error("Wrong interval")
    L = Experiment.check_layout(a,cfg)
    old = build_old_stage(a,cfg)
    mid = combine_bdf2_old(a,s,cfg;bc,old_n=old)
    t = stage_terms(s,old,cfg,bc,L,GAMMA*dt,0.5,1+B_BDF,stem*"-mid.f64")
    u = stage_terms(b,mid,cfg,bc,L,C2*dt,1.,1.,stem*"-end.f64")
    # Quadratic correction included in the BDF history by StageHistory.jl.
    q = B_BDF*(1+B_BDF)*sum(binding_quadratic(k,a.r,s.m,a.m,(s.rho[k]-a.rho[k])*old.dV[k])
                               for k in 1:a.nz)
    prior,final = (_energy_components(st,cfg,bc.ext_halo) for st in (a,b))
    change(key) = Float64(getproperty(final,key)-getproperty(prior,key))
    delta = (;internal=change(:E_int),kinetic=change(:E_kin),turb=change(:E_turb),
             potential=change(:E_grav),radiation=change(:E_rad))
    cols = state_lyman_cols(b,cfg)
    for k in 1:a.nz
        offsets = energy_spacing(b,cfg,cols,k)
        Experiment.append_row(joinpath(out,"shells.csv"),(;tag...,k,mid=t.gas[k],endpoint=u.gas[k],
            radiation=t.rad[k]+u.rad[k],spacing=u.spacing[k],offsets...,T=b.T[k],r=b.r[k+1]))
    end
    terms = (;gas=sum(t.gas)+sum(u.gas),rad=sum(t.rad)+sum(u.rad),momentum=t.mom+u.mom,
        gravity=delta.potential-(t.grav+u.grav+q),gas_storage=delta.internal-(sum(t.thermal)+sum(u.thermal)),
        rad_storage=delta.radiation-(sum(t.photons)+sum(u.photons)),
        line=parse(Float64,row["escaped_erg"])-parse(Float64,row["held_erg"]))
    imbalance = parse(Float64,row["imbalance"])
    result = (;tag...,dt,imbalance,terms...,remainder=imbalance-sum(values(terms)),delta...)
    Experiment.append_row(joinpath(out,"terms.csv"),result)
    println(result)
    flush(stdout)
end

function audit_components(lit,root,inputs,out,steps...)
    replay_tables(lit,root)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.mesh.mode==:eulerian && cfg.hydro.compatible_gravity_work &&
        cfg.hydro.gravity==:newtonian && bc.outer_kind==:inflow || error("Unexpected gravity or grid")
    continuous = !isempty(steps)
    continuous && !all(==(1),diff(parse.(Int,collect(steps)))) &&
        error("Expected consecutive steps")
    mkdir(out)
    previous_interval = nothing
    for step in (continuous ? steps : ("488","530"))
        folder = joinpath(inputs,step)
        cp(joinpath(folder,"ledger.csv"),joinpath(out,"$step.csv"))
        rows = readlines(joinpath(folder,"ledger.csv"))
        header = split(first(rows),',')
        for line in rows[2:end]
            row = Dict(zip(header,split(line,',')))
            row["step"] == step || error("Unexpected ledger step")
            decompose(root,folder,out,cfg,bc,row;previous_interval)
        end
        continuous && (previous_interval = folder)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && audit_components(ARGS...)
