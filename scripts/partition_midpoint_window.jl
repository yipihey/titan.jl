# Attribute the ledger to the actual held-line rows. Reconstruct the
# continuum independently and compare each row before combining them.
include("cloud_refined_balance.jl")

# Independently evaluate the binding energy and its endpoint tangent.
# Use 256-bit arithmetic so differences of whole shell energies remain
# meaningful even where the change in enclosed mass is tiny.
function binding_error(a,s,b,k)
    V = BigFloat(zone_volume(a.r[k],a.r[k+1],true))
    mass(x) = BigFloat(x.rho[k])*V
    potential(x,j) = j==1 ? BigFloat(0) : -BigFloat(G_NEWTON)*x.m[j]/x.r[j]
    phi(x) = (potential(x,k)+potential(x,k+1))/2
    binding(x) = mass(x)*phi(x)
    diff(f) = f(b)-f(s)-BigFloat(B_BDF)*(f(s)-f(a))
    Float64(diff(binding)-mass(b)*diff(phi)-phi(b)*diff(mass))
end

function partition_window(lit,root,pin,raw,out,control=nothing)
    verify_cloud_inputs(root,pin,[259,263])
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    initial = archived_cloud_state(root,cfg,259)
    goal = _clock(archived_cloud_state(root,cfg,263))
    L = Experiment.check_layout(initial,cfg)
    replay_tables(lit,cfg)
    mkdir(out)
    binding_work = !isnothing(control)
    isdefined(Titan.Gravity,:binding_quadratic)==binding_work || error("Wrong solver revision for trial")
    function checked(name,dir=raw)
        s,c = load_checkpoint(joinpath(dir,name*".h5"))
        c == cfg || error("Configuration mismatch")
        s
    end
    function readrows(stem,stage)
        file = joinpath(raw,stem*"-$stage.f64")
        v = zeros((initial.nz+1)*L.neqn)
        filesize(file)==sizeof(v) || error("Incomplete residual vector")
        read!(file,v)
        all(isfinite,v) || error("Nonfinite residual")
        v
    end
    budgets = numeric_table(joinpath(raw,"budgets.csv"))
    stages = numeric_table(joinpath(raw,"stage-energy.csv"))
    length(budgets)==length(stages) || error("Unmatched steps")
    pos = 0
    for bins in (1,2,4)
        window = !binding_work && bins==1
        source = binding_work ? control : raw
        a = window ? initial : checked("b1-264-end",source)
        stop = window ? goal : _clock(checked("b1-265-end",source))
        while _clock(a) < stop
            pos += 1
            r,record = stages[pos],budgets[pos]
            step = a.step+1
            (r.bins,r.step,r.dt_used)==(record.bins,record.step,record.dt_s)==(bins,step,r.dt_used) ||
                error("Unmatched budgets")
            id = (;step,bins,seq=step-(window ? 259 : 264))
            stem = "b$bins-$step"
            s,b = checked(stem*"-tr-only"),checked(stem*"-end")
            b.step==step && b.dt==r.dt_used &&
                Titan.State.clock_after(_clock(a)...,b.dt)==_clock(b)==(record.time_s,record.time_lo_s) ||
                error("Mismatched clocks")
            tr,en = readrows(stem,"tr"),readrows(stem,"bdf")
            rows = [(;id...,k,tr=tr[(k-1)*L.neqn+L.it],bdf=en[(k-1)*L.neqn+L.it]) for k in 1:b.nz]
            (;t,u,row) = partition_step(out,id,a,s,b,cfg,bc,L,r,rows;binding_work)
            correction = [binding_error(a,s,b,k) for k in 1:b.nz]
            gscale = abs(B_BDF*self_quadratic(a,b))+abs((1+B_BDF)*self_quadratic(s,b))
            # Allow one spacing per term for each of the two floating
            # reductions and the subtraction in the quadratic check.
            abs(sum(correction)-row.temporal) <= (2*b.nz+1)*eps(gscale) ||
                error("Binding increment does not match quadratic identity")
            fraction = correction ./ (u.mass .* u.cs.^2)
            peak = argmax(abs.(correction))
            rel = argmax(abs.(fraction))
            Experiment.append_row(joinpath(out,"binding.csv"),
                (;id...,temporal=sum(correction),gross=sum(abs,correction),
                  peak,peak_erg=correction[peak],rel,rel_fraction=fraction[rel]))
            # Match the published reduction order (magnitudes within each
            # shell, then shells). Check individual rows independently below.
            accepted = Experiment.radiation_budget(b,L,(;midpoint_rows=tr,endpoint_rows=en),
                (;ok=true,mode=:trbdf2,dt_used=b.dt))
            all(k->getproperty(record,k)==getproperty(accepted,k),keys(accepted)) &&
                r.imbalance==record.imbalance || error("Different published energy ledger")
            for k in 1:b.nz
                off = (k-1)*L.neqn
                for g in 1:L.ng
                    j = off+idx_E(L,g)
                    x = (GAMMA*b.dt)*(1+B_BDF)*tr[j]
                    y = C2*b.dt*en[j]
                    x == t.continuum[g,k] && y == u.continuum[g,k] ||
                        error("Independent reconstruction disagrees at $step, $k, $g")
                end
            end
            for (stage,p,state,F,h) in (("tr",t,s,tr,(1+B_BDF)*(GAMMA*b.dt)),("bdf",u,b,en,C2*b.dt))
                for k in 1:b.nz
                    off = (k-1)*L.neqn
                    energy = h*F[off+L.it]
                    radiation = sum(view(p.continuum,:,k))
                    # Total thermal equations already contain transport.
                    # Adding continuum rows there counts the residual twice.
                    total = p.therm[k] ? energy : energy+radiation
                    acoustic = p.mass[k]*p.cs[k]^2
                    v = stage=="tr" ? 0.5*(a.u[k]+s.u[k]) : b.u[k]
                    mom = k>1 ? h*v*F[off+L.iu] : 0.
                    record = (;id...,stage,k,combined=p.therm[k],energy,radiation,total,acoustic,
                        fraction=total/acoustic,momentum_inner=mom,temperature=state.T[k],
                        density=state.rho[k],mass_residual_g=p.mass_row[k])
                    Experiment.append_row(joinpath(out,"stages.csv"),record)
                end
            end
            println((;bins,step,row.imbalance,row.gas,row.radiation,row.gravity,row.remainder))
            flush(stdout)
            a = b
        end
        _clock(a)==stop || error("Missed clock")
    end
    pos==length(stages) || error("Unexpected trailing steps")
    verify_cloud_inputs(root,pin,[259,263])
end

abspath(PROGRAM_FILE)==(@__FILE__) && partition_window(ARGS...)
