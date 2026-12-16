# Measure the effect of a known fractional LW perturbation on the
# existing radiation and chemical sources. No time evolution.
include("../scripts/stream_lw_exposure.jl")

function audit_exchange(lit,root,pin,schedule,series,out,origin,first_step,last_step)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    contract=mixed_trial_contract(stream_contract(root,pin,schedule,128,true),origin)
    @assert origin<first_step-1<=last_step-1
    previous=native_trial(series,first_step-1,contract).st
    tol=cfg.solver.dterr_rtol
    @assert 0<tol<1 && previous.step==first_step-1
    mkdir(out)
    for n in first_step:last_step
        packet=native_trial(series,n,contract)
        st=packet.st
        @assert st.step==n && packet.cfg==cfg && previous.r==st.r && st.dt>0
        @assert Titan.State.clock_after(previous.time,previous.time_lo,st.dt)==(st.time,st.time_lo)
        L=Experiment.check_layout(st,cfg)
        @assert L.ng==6 && get_photo_table(L.ng,cfg.radiation.edges_ev).g_lw==3
        a=lw_probe(st,cfg,bc,L)
        for change in (:previous,:minus,:plus)
            trial=copy(st)
            if change==:previous
                trial.E[3,:]=previous.E[3,:]
                trial.F[3,:]=previous.F[3,:]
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
            Experiment.append_row(joinpath(out,"response.csv"),(;step=n,st.dt,change,tol,
                response...,chemical,zone,absorption=absorption[3],emission=emission[3],
                lines=lines[3],net=net[3],other))
        end
        @assert a==lw_probe(st,cfg,bc,L)
        previous=st
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)==9 || error("Expected TABLES ROOT PIN SCHEDULE SERIES OUT ORIGIN FIRST LAST")
audit_exchange(ARGS[1:6]...,parse.(Int,ARGS[7:9])...)
