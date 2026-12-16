# Advance from a cooler cloud. Later checkpoints supply only interval lengths.
include("ion_reversal.jl")

function approach_contract(series,root,start,N)
    contract=reversal_contract(series,root,N)
    contract["start"]=start
    contract["driver"]["ion_approach"]=Experiment.digest(@__FILE__)
    contract["inputs"]=[Experiment.digest(joinpath(early_segment(series,j),"checkpoint-$j","stream.h5"))
                        for j in start:303]
    contract
end

function approach(series,root,tables,out,start,N,last,prior=nothing)
    @assert 254<=start<last<=303 && N>=1
    contract=approach_contract(series,root,start,N)
    seed=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    continuum,field,duration,cfg,data,hydro,initial=transport_initial(series,root,tables,start)
    model=Moving.model(hydro,continuum)
    state=merge(field,initial)
    lines=Lines.H2Coupling(data,length(model.mass))
    held=zeros(length(model.mass))
    first=start
    if isnothing(prior)
        save_initial(out,model,state)
    else
        s=IonCheckpoint.read_checkpoint(prior,contract)
        @assert model.mass==s.mass && start<s.start<last
        first=s.start
        state=s.state
        held=s.held
        mkdir(out)
    end
    stage=joinpath(out,"attempt")
    # Buffer unaccepted observations separately. The solver works on
    # trial arrays. Each line sweep starts from its own Boltzmann guess.
    function interval(old,loss,n,i,parts,span)
        key=(;n,i,N=parts,dt=span/parts)
        mkdir(stage)
        result=try
            moving_attempt(stage,key,model,old,lines,cfg,loss)
        catch err
            err isa Moving.NoDescent || rethrow()
            Experiment.append_row(joinpath(out,"reject.csv"),(;key...,err.reason,
                row=err.index[1],k=err.index[2],err.score))
            mv(stage,joinpath(out,"rejected-$n-$i-$parts"))
            more=Base.checked_mul(parts,2)
            (i-1)/parts<(2i-1)/more<i/parts || rethrow()
            middle,power=interval(old,loss,n,2i-1,more,span)
            return interval(middle,power,n,2i,more,span)
        end
        for f in readdir(stage)
            target=joinpath(out,f)
            if isfile(target)
                open(joinpath(stage,f)) do input
                    readline(input)
                    open(target,"a") do output
                        write(output,read(input))
                    end
                end
            else
                mv(joinpath(stage,f),target)
            end
        end
        rm(stage;recursive=true)
        result
    end
    for n in first:last-1
        b=native_trial(early_segment(series,n+1),n+1,seed)
        @assert b.cfg==cfg
        span=b.st.dt
        for i in 1:N
            state,held=interval(state,held,n,i,N,span)
        end
        point=(;state,held,start=n+1,dt=span,mass=model.mass)
        dir=joinpath(out,"checkpoint-$(n+1)")
        IonCheckpoint.write_checkpoint(dir,contract,point)
        @assert isequal(point,IonCheckpoint.read_checkpoint(dir,contract))
        println((step=n+1,central=state.gas[1].T,u=state.u[2],r=state.r[2]))
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (7,8) || error("Expected SERIES BOUNDARY TABLES NEW_OUT START PARTS LAST [PRIOR]")
    approach(ARGS[1:4]...,parse.(Int,ARGS[5:7])...,ARGS[8:end]...)
end
