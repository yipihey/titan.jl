# Measure the effect of a known fractional LW perturbation on the
# existing radiation and chemical sources. No time evolution.
include("../scripts/stream_lw_exposure.jl")

function audit_exchange(lit,root,pin,schedule,series,out,origin,first_step,last_step,coverage=nothing)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    contract=mixed_trial_contract(stream_contract(root,pin,schedule,128,true),origin)
    @assert origin<first_step-1<=last_step-1
    previous=native_trial(series,first_step-1,contract).st
    tol=cfg.solver.dterr_rtol
    @assert 0<tol<1 && previous.step==first_step-1
    changes=(:previous,:minus,:plus)
    if coverage!==nothing
        # Independent group integral from check_lw_control.py. Use only
        # the central shell, where the trial need not represent an incident field.
        header,records...=readlines(coverage)
        @assert startswith(header,"step,centre_T,centre_E,planck,")
        @assert length(records)==last_step-first_step+1
        changes=(changes...,:central_planck)
    end
    mkdir(out)
    for n in first_step:last_step
        packet=native_trial(series,n,contract)
        st=packet.st
        @assert st.step==n && packet.cfg==cfg && previous.r==st.r && st.dt>0
        @assert Titan.State.clock_after(previous.time,previous.time_lo,st.dt)==(st.time,st.time_lo)
        L=Experiment.check_layout(st,cfg)
        @assert L.ng==6 && get_photo_table(L.ng,cfg.radiation.edges_ev).g_lw==3
        a=lw_probe(st,cfg,bc,L)
        for change in changes
            trial=copy(st)
            if change==:previous
                trial.E[3,:]=previous.E[3,:]
                trial.F[3,:]=previous.F[3,:]
            elseif change==:central_planck
                row=split(records[n-first_step+1],',')
                @assert parse(Int,row[1])==n && parse(Float64,row[2])==st.T[1]
                E=st.E[3,1]
                @assert parse(Float64,row[3])==E && E>0
                trial.E[3,1]=parse(Float64,row[4])
                @assert isfinite(trial.E[3,1]) && trial.E[3,1]>0
                cs=a.exchange.cs[1]
                # With frozen opacity, dE/dt = -ρ c κ_E E plus forcing.
                # τ refers to one step, not to a geometrical path.
                tau=st.dt*st.rho[1]*a.exchange.absorption[3,1]/E
                @assert isfinite(tau) && tau>=0
                stored=(trial.E[3,1]-E)/(st.rho[1]*cs^2)
                Experiment.append_row(joinpath(out,"central.csv"),(;step=n,cs,tau,stored,
                    fixed_absorption=tau*stored))
            else
                # Preserve F/(cE) by scaling all incoming and outgoing
                # moments by the same factor. Use the configured rtol
                # solely as an amplitude for a controlled perturbation.
                factor=change==:minus ? 1-tol : 1+tol
                trial.E[3,:].*=factor
                trial.F[3,:].*=factor
            end
            b=lw_probe(trial,cfg,bc,L)
            response=exchange_response(st,a,b)
            chemical,zone=findmax(st.dt .* abs.(a.rate.-b.rate) ./ a.n)
            @assert isfinite(chemical)
            i=response.shell
            scale=st.dt/a.exchange.cs[i]^2
            delta(field)=(getproperty(b.exchange,field)[:,i].-getproperty(a.exchange,field)[:,i]).*scale
            absorption=delta(:absorption)
            emission=delta(:emission)
            lines=delta(:lines)
            net=absorption.-emission.-lines
            other=sum(abs,net[g] for g in eachindex(net) if g!=3)
            file=change==:central_planck ? "thermal.csv" : "response.csv"
            Experiment.append_row(joinpath(out,file),(;step=n,st.dt,change,tol,
                response...,chemical,zone,absorption=absorption[3],emission=emission[3],
                lines=lines[3],net=net[3],other))
        end
        @assert a==lw_probe(st,cfg,bc,L)
        previous=st
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS) in (9,10) || error("Expected TABLES ROOT PIN SCHEDULE SERIES OUT ORIGIN FIRST LAST [COVERAGE]")
audit_exchange(ARGS[1:6]...,parse.(Int,ARGS[7:9])...,ARGS[10:end]...)
