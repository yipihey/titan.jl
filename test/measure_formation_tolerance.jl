# Read back both accepted stages. Pair each actual gas or total-thermal
# row with the separate group residuals before forming the energy sum.
include("../scripts/cloud_refined_balance.jl")
include("inverse_area_trial.jl")

# Replay the observed H2 powers at their exact position in the sum. Moving
# them after the gravity correction changes rounding in nearly closed rows.
const held_power = Ref(Float64[])
function inspect_stage(out,name,j,st,prior,s,cfg,bc,L,dt,theta,w,held)
    @assert [x.k for x in held]==collect(1:st.nz)
    @assert all(x->x.step==624 && x.j==j,held)
    held_power[] = [x.loss for x in held]
    sink = _line_snapshot(st,prior,cfg,bc,L,dt,theta,nothing)
    empty!(held_power[])
    @assert sink[:rad_therm]==s.therm && build_old_stage(st,cfg).e_int==s.energy
    # Evaluate only the local EOS response. Hold density, composition,
    # radiation and both stage histories fixed. Never update the solution.
    function neighbor(f)
        trial = copy(st)
        trial.T .= f.(st.T)
        build_old_stage(trial,cfg).e_int
    end
    lower,upper = neighbor(prevfloat),neighbor(nextfloat)
    for k in 1:st.nz
        rad = view(s.continuum,:,k)
        offset = (k-1)*L.neqn
        actual = sink[:residual][offset+L.it]
        @assert actual==held[k].residual
        @assert all(g->w*dt*sink[:residual][offset+idx_E(L,g)]==rad[g],1:L.ng)
        mass = stored_density(st,k)*prior.dV[k]
        change(x) = w*Float64(mass*(x[k]-s.energy[k]))
        e = s.energy[k]
        spacing = w*Float64(mass*min(nextfloat(e)-e,e-prevfloat(e)))
        row = (;name,j,k,seconds=w*dt,combined=Int(s.therm[k]),acoustic=w*(s.mass[k]*s.cs[k]^2),
               actual,loss=held[k].loss,radiation=sum(rad),gross=sum(abs,rad),
               lower=change(lower),upper=change(upper),spacing,T_K=st.T[k],rho=st.rho[k])
        Experiment.append_row(joinpath(out,"cells.csv"),row)
    end
end

function measure_tolerance(lit,root,trials,out)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,base,bc = verified_replay_context(root,pin,623:624)
    a = archived_cloud_state(root,base,623)
    replay_tables(lit,root)
    L = Experiment.check_layout(a,base)
    mkdir(out)
    for name in ("control","area","tight_control","tight_area")
        inverse_area_trial[] = endswith(name,"area")
        dir = joinpath(trials,name)
        mid,cfg = load_checkpoint(joinpath(dir,"tr-624.h5"))
        b,d = load_checkpoint(joinpath(dir,"trial-624.h5"))
        @assert cfg==d && b.step==624 && b.dt==stop.dt && _clock(b)==_clock(stop)
        expected = Titan.Config.config_to_dict(base)
        startswith(name,"tight_") && (expected["solver"]["newton_tol"]=1e-7)
        @assert isequal(expected,Titan.Config.config_to_dict(cfg))
        name=="control" && @assert isequal(b,stop)
        (;old,t,u,delta,temporal) = interval_terms(a,mid,b,cfg,bc,L)
        hist = combine_bdf2_old(a,mid,cfg;bc,old_n=old)
        held = numeric_table(joinpath(dir,"held.csv"))
        @assert length(held)==2*b.nz
        inspect_stage(out,name,1,mid,old,t,cfg,bc,L,GAMMA*b.dt,0.5,1+B_BDF,held[1:b.nz])
        inspect_stage(out,name,2,b,hist,u,cfg,bc,L,C2*b.dt,1.,1.,held[b.nz+1:end])
        gravity = delta(:E_grav)+(t.boundary+u.boundary)-(t.gravity+u.gravity)-temporal
        gas_store = delta(:E_int)-(t.internal+u.internal)
        rad_store = delta(:E_rad)-(sum(t.stored)+sum(u.stored))
        keys = (:E_int,:E_kin,:E_rad,:E_grav,:E_turb)
        row = (;name,b.dt,cfg.solver.newton_tol,cfg.solver.h2_coupling_tol,gas_store,rad_store,
               gravity,momentum=t.momentum+u.momentum,dE=sum(delta,keys),abs_dE=sum(k->abs(delta(k)),keys))
        Experiment.append_row(joinpath(out,"parts.csv"),row)
    end
    verify_cloud_inputs(root,pin,623:624)
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
install_density(["if line_loss !== nothing" =>
    """if !isempty(Main.held_power[])
                R[off + L.it] += Main.held_power[][k]
            elseif line_loss !== nothing"""])
Base.invokelatest(measure_tolerance,ARGS...)
