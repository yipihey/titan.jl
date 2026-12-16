# Offline probe of full Newton updates on the first line pass.
# This diagnostic has no acceptance path. Each iterate must match the
# stored trajectory before attributing its residual to angular feedback.
include("ion_clock.jl")

function unit_update(model,old,dt,s,correction)
    step=reshape(correction,Moving.B,:)
    v=copy(s.u)
    v[2:end-1].-=step[end,1:end-1]
    lo=copy(s.t.ir_lo)
    y=[Transport.update(g,view(step,:,k),1.,true,lo,k) for (k,g) in enumerate(s.t.y)]
    Moving.trial(model,old,dt,v,y,lo,s.m.rho)
end

function problem(folder,contract,model,j)
    prev=IonCheckpoint.read_checkpoint(joinpath(folder,"step-$(j-1)","checkpoint"),contract)
    point=IonCheckpoint.read_checkpoint(joinpath(folder,"step-$j","checkpoint"),contract)
    base=merge(model,(linepower=prev.held,))
    old=prev.state
    dt=point.dt
    (;base,old,dt)
end

function probe(folder,contract,model,j,out)
    (;base,old,dt)=problem(folder,contract,model,j)
    s=Moving.initial_trial(base,old,dt,old)
    prior=nothing
    series=readlines(joinpath(folder,"step-$j","newton.csv"))
    header=Tuple(Symbol.(split(first(series),',')))
    for line in series[2:end]
        a=NamedTuple{header}(Tuple(parse.(Float64,split(line,','))))
        a.pass==1 || break
        iter=Int(a.iter)
        @assert (a.dt,a.score,a.other,a.force,a.row,a.k,a.u,a.T)==(dt,s.score,
            maximum(i->i[1]==14 ? 0. : abs(s.t.raw[i]/s.t.scale[i]),CartesianIndices(s.t.raw)),
            s.force,s.where[1],s.where[2],s.u[2],s.t.states[1].T) (j,iter,s.score,a.score)
        if prior!==nothing
            # Hold only the previous angular factors. State, geometry, columns,
            # opacities, transport and the normalization are those of this iterate.
            frozen=Transport.evaluate(s.m,old,dt,s.a,s.t.y;fixed=prior,ir_lo=s.t.ir_lo)
            row=13
            norm(t)=abs.(t.raw[row,:]./s.t.scale[row,:])
            actual,k=findmax(norm(s.t))
            lagged=maximum(norm(frozen))
            delta=maximum(abs.((s.t.raw[row,:].-frozen.raw[row,:])./s.t.scale[row,:]))
            Experiment.append_row(out,(;limit=contract["limit"],step=j,dt,iter,
                s.score,row=s.where[1],zone=s.where[2],k,actual,lagged,delta))
        end
        s.score<=1e-8 && break
        prior=s.t.fac
        A,b=Moving.tangent(base,old,dt,s)
        s=unit_update(base,old,dt,s,A\b)
    end
    @assert s.score<=1e-8
end

function samples(visit,source,boundary,tables,root)
    seed=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    sample=native_trial(source,260,seed)
    continuum,_,cfg,data,hydro,_=transport_seed(sample,boundary,tables)
    @assert cfg.radiation.edges_ev[1:2]==[0.7551,11.2]
    model=Moving.model(hydro,continuum)
    for (i,limit) in enumerate((.2,.1,.05))
        contract=clock_contract(source,boundary,260,limit)
        for j in (42,100,123)
            visit(joinpath(root,"level$i"),contract,model,j,cfg,data)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    ispath(ARGS[5]) && error("Choose a fresh output")
    samples(ARGS[1:4]...) do folder,contract,model,j,cfg,data
        probe(folder,contract,model,j,ARGS[5])
    end
end
