# Offline experiment on Run 98. Choose among adjacent representable
# roots only after the existing IR-inclusive correction fails gas closure.
include("hot_control.jl")
const TS=Titan.Trbdf2
const reports=NamedTuple[]

function choose_rounding!(trial,st,after,nk,L,k,dt,θ,room,tol)
    @assert L.ng==6
    rows=after[:residual]
    off=(k-1)*L.neqn
    row(g)=rows[off+Titan.Residuals.idx_E(L,g)]
    dm=after[:dm][k]
    energy=dm*after[:cs][k]^2
    scale=dt/energy/tol
    gas=(rows[off+L.it]-sum(row(g) for g in 1:L.ng))*scale
    storage=TS.zone_volume(st.r[k],st.r[k+1],true)/dt
    # Group 1 has its own two-word storage. Leave it at the full precision
    # proposal. Masked rows and separate gas equations are never adjusted.
    options=NamedTuple[]
    for g in 2:L.ng
        nk.floor_mask[off+Titan.Residuals.idx_E(L,g)] && continue
        exchange=θ*dm*(TS.C_LIGHT*after[:kap_E][g,k])
        slope=storage+exchange
        r=row(g)
        isfinite(slope) && slope>0 && r!=0 || continue
        e=trial.E[g,k]
        neighbor=r>0 ? prevfloat(e) : nextfloat(e)
        before=st.E[g,k]
        isfinite(neighbor) && neighbor>0 && before>0 || continue
        change=abs(neighbor-before)/before
        change<=room || continue
        de=neighbor-e
        other=r+slope*de
        (other==0 || signbit(other)!=signbit(r)) || continue
        push!(options,(;g,neighbor,change,gas=-exchange*de*scale,
                        cost=(abs(other)-abs(r))*scale))
    end
    # Up to five independent binary roundings. Minimize the predicted
    # local sum of absolute radiation defects subject to the gas test.
    best=Inf
    choice=0
    predicted=gas
    for bits in 1:((1<<length(options))-1)
        q=gas
        cost=0.
        for (i,o) in enumerate(options)
            isodd(bits>>(i-1)) || continue
            q+=o.gas
            cost+=o.cost
        end
        if abs(q)<=1 && cost<best
            best,choice,predicted=cost,bits,q
        end
    end
    groups=0
    change=0.
    for (i,o) in enumerate(options)
        isodd(choice>>(i-1)) || continue
        groups |= 1<<(o.g-1)
        trial.E[o.g,k]=o.neighbor
        change=max(change,o.change)
    end
    (;k,available=length(options),groups,gas,predicted,change)
end

function alternate(st,trial,old,nk,cfg,bc,L,dt,θ,after,change,status,tol)
    TS._held_gas_closed(after,L,dt,tol) && return trial,after,change
    st.ir_lo==trial.ir_lo && view(st.E,1,:)==view(trial.E,1,:) && return trial,after,change
    candidate=copy(trial)
    tested=NamedTuple[]
    for k in 1:st.nz
        after[:rad_therm][k] || continue
        rows=after[:residual]
        off=(k-1)*L.neqn
        gas=rows[off+L.it]-sum(rows[off+Titan.Residuals.idx_E(L,g)] for g in 1:L.ng)
        TS._gas_row_closed(gas,after[:dm][k],after[:cs][k],dt,tol) && continue
        push!(tested,choose_rounding!(candidate,st,after,nk,L,k,dt,θ,tol-status.dmax,tol))
    end
    possible=!isempty(tested) && all(r->r.groups!=0,tested)
    actual=possible ? TS._line_snapshot(candidate,old,cfg,bc,L,dt,θ,nothing) : after
    for row in tested
        k=row.k
        off=(k-1)*L.neqn
        rows=actual[:residual]
        gas=rows[off+L.it]-sum(rows[off+Titan.Residuals.idx_E(L,g)] for g in 1:L.ng)
        ratio=gas*dt/(actual[:dm][k]*actual[:cs][k]^2)/tol
        push!(reports,(;call=calls[],dt,theta=θ,row...,possible,ratio,
                        closed=TS._held_gas_closed(actual,L,dt,tol)))
    end
    possible || return trial,after,change
    candidate,actual,max(change,maximum(r.change for r in tested))
end

function install_rounding(root)
    file,body=source_function(root,"solver/ThermalClosure.jl","_check_thermal_trial!";
        supported=("d8ffe336722c7262c18c2d5036866714959dfe8f22e6bb65e0a93f03da792941",))
    point="    after[:rad_therm]==check.combined"
    @assert count(point,body)==1
    # Repeat size and row checks for the new trial. Keep the subsequent
    # gas, radiation, merit and convection checks exactly as written.
    update="""    after[:rad_therm]==check.combined || return nothing
    trial,after,change=Main.alternate(st,trial,old,nk,cfg,bc,L,dt,θ,after,change,status,tol)
    change>0 && status.dmax+change<=tol || return nothing
"""
    Base.include_string(TS,replace(body,point=>update*point),file)
end

function experiment(lit,root,out,parts=1)
    cfg=load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    st=archived_cloud_state(root,cfg,665)
    goal=_clock(archived_cloud_state(root,cfg,667))
    @assert Titan.State.clock_after(_clock(st)...,st.dt_next)==goal
    @assert parts in (1,2,4)
    targets=[Titan.State.clock_after(_clock(st)...,st.dt_next*(i/parts)) for i in 1:parts]
    @assert last(targets)==goal
    mkdir(out)
    advance_window(lit,root,out,st,cfg,bc,targets,_->false;record_thermal=true)
    parts>1 && Experiment.append_row(joinpath(out,"trace.csv"),(;parts,candidates=length(reports),
        decisions=length(endings),estimates=length(history)))
    for (file,rows) in (("changes",reports),("returns",endings),("errors",history))
        for row in rows
            Experiment.append_row(joinpath(out,file*".csv"),row)
        end
    end
end

@assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS) in (3,4)
install_observer(ARGS[2];transform=trace)
install_rounding(ARGS[2])
if length(ARGS)==3
    Base.invokelatest(experiment,ARGS...)
else
    @assert ARGS[4]=="--refine"
    mkdir(ARGS[3])
    for parts in (2,4)
        empty!(reports)
        empty!(endings)
        empty!(history)
        calls[]=0
        Base.invokelatest(experiment,ARGS[1],ARGS[2],joinpath(ARGS[3],"parts-$parts"),parts)
    end
end
