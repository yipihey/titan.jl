include("precision_stages.jl")

function profile(path,id,stage,s)
    for (k,a) in enumerate(s.gas)
        z=NamedTuple{TR.SPECIES}(Tuple(a.z))
        rad=NamedTuple{(:E1,:E2,:E3,:E4,:E5,:E6)}(Tuple(s.E[:,k]))
        Experiment.append_row(path,(;id,stage,k,a.rho,a.energy,z...,rad...,lo=s.ir_lo[k],
            T=get(a,:T,NaN),p=get(a,:pressure,NaN)))
    end
end

function measure(path,id,name,m,q)
    for k in eachindex(m.cells)
        t=q.t
        Experiment.append_row(path,(;id,name,k,volume=m.volume[k],mass=m.mass[k],
            outer=sum(t.power[:,k+1]),inner=sum(t.power[:,k]),
            thermal=t.thermal[k],inventory=t.states[k].inventory,gas=t.raw[11,k],
            defect=maximum(abs,t.raw[:,k]./t.scale[:,k]),iter=q.iter))
    end
end

function evolve(out,m,start,mat,span,parts,method)
    stepfile=joinpath(out,"steps.csv")
    storage=joinpath(out,"profiles.csv")
    measures=joinpath(out,"residuals.csv")
    old=start
    dt=span/parts
    for j in 1:parts
        id=string(method,"-",parts,"-",j)
        @show id
        flush(stdout)
        failure=nothing
        if method!==:be
            a=Stages.attempt(m,old,dt,mat)
            failure=a.failure
            measure(measures,id,:tr,m,a.tr)
            profile(storage,id,:midpoint,a.tr.state)
            profile(storage,id,:internal,a.internal)
            if !isnothing(failure)
                @show failure
            else
                result=a.bdf
            end
        end
        be=method===:be || !isnothing(failure)
        if be
            result=Stages.backward(m,old,dt,mat)
        end
        measure(measures,id,be ? :be : :bdf,m,result)
        old=result.state
        profile(storage,id,:end,old)
        Experiment.append_row(stepfile,(;id,parts,j,dt,be,
            shell=isnothing(failure) ? 0 : failure.shell,field=isnothing(failure) ? :none : failure.field,
            value=isnothing(failure) ? 0. : failure.value))
    end
end

function compare(lit,root,levels,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && !ispath(out)
    mkdir(out)
    pin=joinpath(root,"pin","prefix.sha256")
    st,cfg,_=verified_replay_context(root,pin,[1328])
    replay_tables(lit,cfg)
    par=Titan.FreeEnergyEOS.eos_parameters(cfg.microphysics)
    model=spectra(levels)[4]
    mat=Stages.Closure(par,T->IE.partition(T,model),1.e-8)
    m,old=initial(st,cfg,par)
    profile(joinpath(out,"profiles.csv"),"initial",:start,old)
    for parts in (1,2,4,8), method in (:tr,:be)
        @time evolve(out,m,old,mat,st.dt,parts,method)
        flush(stdout)
    end
    probe(out,m,old,mat,st.dt)
    verify_cloud_inputs(root,pin,[1328])
end

compare(ARGS...)
