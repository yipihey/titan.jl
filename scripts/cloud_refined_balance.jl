# Reconstruct both stages of each accepted step of a --save-substeps
# refinement. Compare to an independent archive when supplied. A dash
# checks the stage dumps against the replay's own published endpoints.
include("cloud_ledger_rows.jl")
using Titan.EnergyLedger: _Wide
using Titan.Constants: CHI_H_ERG, M_H

function numeric_table(path)
    raw = readlines(path)
    length(raw)>1 || error("Empty table $path")
    names = Tuple(Symbol.(split(first(raw),',')))
    map(raw[2:end]) do line
        data = Tuple(parse.(Float64,split(line,',')))
        all(isfinite,data) || error("Nonfinite value in $path")
        NamedTuple{names}(data)
    end
end

# Remove the radiation contribution in combined thermal rows. Subtracting
# the recomputed gas row without explicit lines recovers the held loss.
function resolved_gas(stage,k,power,duration)
    rad = stage.therm[k] ? sum(view(stage.continuum,:,k)) : 0.
    actual = duration*power - rad
    (;actual,held=actual-stage.gas[k])
end

@inline stored_density(st,k) = hasproperty(st,:rho_lo) && !isempty(st.rho_lo) ?
    _Wide(st.rho[k],st.rho_lo[k]) : _Wide(st.rho[k])

function partition_step(out,id,a,s,b,cfg,bc,L,r,thermal; binding_work=false)
    (;old,t,u,delta,temporal) = interval_terms(a,s,b,cfg,bc,L)
    dt1 = (1+B_BDF)*(GAMMA*b.dt)
    dt2 = C2*b.dt
    gas = gas_abs = tr_line = bdf_line = 0.
    # An arbitrary constant reference per gram cancels for an exact
    # mass balance. Choose neutral primordial H as a conditioning probe.
    reference = -cfg.microphysics.x_primordial*CHI_H_ERG/M_H
    transport(j) = _Wide(dt1)*t.flux[j]+_Wide(dt2)*u.flux[j]
    mass_gap = transport(b.nz+1)-transport(1)
    # Temperature is local in this EOS. Radiation, composition and
    # the outward columns are fixed. Only perturb private copies.
    build_old_stage(b,cfg).e_int==u.energy || error("Endpoint EOS differs from residual")
    function neighbor(f)
        trial = copy(b)
        trial.T .= f.(b.T)
        build_old_stage(trial,cfg).e_int
    end
    lower,upper = neighbor(prevfloat),neighbor(nextfloat)
    for k in 1:b.nz
        x = thermal[k]
        (x.step,x.bins,x.seq,x.k)==(id.step,id.bins,id.seq,k) || error("Unmatched thermal row")
        tr = resolved_gas(t,k,x.tr,dt1)
        endpt = resolved_gas(u,k,x.bdf,dt2)
        gas += tr.actual + endpt.actual
        gas_abs += abs(tr.actual) + abs(endpt.actual)
        tr_line += tr.held
        bdf_line += endpt.held
        V = old.dV[k]
        dm = (stored_density(b,k)-stored_density(a,k))*V
        mass_gap += dm
        local_gap = Float64(dm+(transport(k+1)-transport(k)))
        energy = stored_density(b,k)*V*u.energy[k]
        change = Float64(energy-stored_density(a,k)*V*old.e_int[k])
        # Compare the actual rounded products with a wide endpoint
        # difference. The rest of store_gap comes from the stage history.
        first = old.dm[k]*old.e_int[k]
        mid = (s.rho[k]*V)*t.energy[k]
        last = (b.rho[k]*V)*u.energy[k]
        product_gap = change-(last-first)
        storage = t.gas_storage[k]+u.gas_storage[k]
        row = (;id...,k,r_cm=b.r[k+1],tr_gas=tr.actual,bdf_gas=endpt.actual,
               tr_line=tr.held,bdf_line=endpt.held,change,storage,store_gap=change-storage,
               product_gap,mass_row_g=t.mass_row[k]+u.mass_row[k],mass_gap_g=local_gap,
               tr_spacing=(1+B_BDF)*eps(mid),bdf_spacing=eps(last),
               specific_erg_g=u.energy[k],T_K=b.T[k],
               lower_delta=(b.rho[k]*V)*lower[k]-last,upper_delta=(b.rho[k]*V)*upper[k]-last,
               same_T=Int(a.T[k]==b.T[k]),same_rho=Int(a.rho[k]==b.rho[k]))
        all(isfinite,values(row)) || error("Nonfinite gas component")
        Experiment.append_row(joinpath(out,"shells.csv"),row)
    end
    radiation = sum(t.continuum)+sum(u.continuum)
    rad_store = delta(:E_rad)-(sum(t.stored)+sum(u.stored))
    gas_store = delta(:E_int)-(t.internal+u.internal)
    momentum = t.momentum+u.momentum
    gravity = (delta(:E_grav)+(t.boundary+u.boundary))-(t.gravity+u.gravity)
    # The time-corrected solver includes this quadratic increment in
    # the actual thermal rows. Count only the remaining gravity error.
    binding_work && (gravity -= temporal)
    line = r.escaped_erg-r.held_erg
    dE = sum(delta,(:E_int,:E_kin,:E_rad,:E_grav,:E_turb))
    dE_abs = sum(key->abs(delta(key)),(:E_int,:E_kin,:E_rad,:E_grav,:E_turb))
    abs(dE-r.dE_tot)<=5*eps(dE_abs) && r.dE_tot+r.flux_work-r.src_net==r.imbalance ||
        error("Inconsistent ledger")
    remainder = r.imbalance-(radiation+rad_store+gas+gas_store+momentum+gravity+line)
    row = (;id...,r.dt_used,r.imbalance,r.flux_work,radiation,rad_store,gas,gas_store,
           momentum,gravity,line,remainder,temporal,gas_abs,
           tr_held=dt1*r.tr_held_erg_s,bdf_held=dt2*r.bdf_held_erg_s,
           tr_line,bdf_line,r.held_erg,r.escaped_erg,dgas=delta(:E_int),
           mass_gap_g=Float64(mass_gap),reference_erg_g=reference)
    all(isfinite,values(row)) || error("Nonfinite energy component")
    Experiment.append_row(joinpath(out,"terms.csv"),row)
    (;t,u,row)
end

function refined_balance(lit,root,pin,archive,replay,out,steps; levels=(1,2,4,8))
    !isempty(levels) && first(levels)==1 && issorted(levels) && allunique(levels) ||
        error("Expected increasing refinement counts starting at one")
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    laststate,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(laststate,cfg)
    replay_tables(lit,cfg)
    mkdir(out)
    function checked(path)
        state,settings = load_checkpoint(path)
        settings==cfg || error("Changed settings in $path")
        state
    end
    for step in steps
        folder = joinpath(replay,string(step))
        ref = archive=="-" ? folder : joinpath(archive,string(step))
        if archive!="-"
            samefile(folder,ref) && error("Use - for single-run validation")
            read(joinpath(folder,"resolution.csv"))==read(joinpath(ref,"resolution.csv")) ||
                error("Resolution records changed")
        end
        start = archived_cloud_state(root,cfg,step-1)
        energy = numeric_table(joinpath(folder,"stage-energy.csv"))
        thermal = numeric_table(joinpath(folder,"thermal.csv"))
        length(thermal)==length(energy)*start.nz || error("Incomplete thermal records")
        i = 0
        for bins in levels
            a = start
            seq = 0
            while i<length(energy) && energy[i+1].bins==bins
                i += 1
                seq += 1
                r = energy[i]
                (r.step,r.seq)==(step,seq) || error("Unmatched accepted substep")
                stem = joinpath(folder,"bins-$bins-step-$seq")
                s,b = checked(stem*"-tr-only.h5"),checked(stem*"-end.h5")
                b.dt==r.dt_used && b.step==a.step+1 &&
                    Titan.State.clock_after(_clock(a)...,b.dt)==_clock(b) ||
                    error("Changed substep clock")
                shells = view(thermal,(i-1)*a.nz+1:i*a.nz)
                partition_step(out,(;step,bins,seq),a,s,b,cfg,bc,L,r,shells)
                a = b
            end
            seq>=bins && isequal(a,checked(joinpath(ref,"bins-$bins.h5"))) ||
                error("Did not reproduce step $step with $bins bins")
        end
        i==length(energy) || error("Unexpected refinement")
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    refined_balance(ARGS[1:6]...,parse.(Int,ARGS[7:end]))
end
