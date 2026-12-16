# Time the same physical step, including Newton and continuum work, with
# and without exact repeats of the H₂ transfer. Keep observations in memory.
include("ion_radhydro.jl")

function measure_transfer(base,old,lines,cfg,dt,enabled)
    held=zeros(length(base.mass))
    events=NamedTuple[]
    trace=NamedTuple[]
    hits=Int[]
    function record(a)
        (;pass,result,stats,check,ws,reused)=a
        reused && push!(hits,pass)
        fields=(;ws.pops,ws.Jbar,ws.Lstar,ws.β_eff,ws.J_eff,ws.Λ_net,ws.Λ_cont,
                ws.Λ_coll,ws.luminosity)
        push!(events,deepcopy((;pass,result.state,stats,check,fields)))
    end
    Lines.step(base,old,dt,lines,cfg,held;solve=Moving.step,observe=a->push!(trace,a),
               report=record,reuse=true,reuse_lines=enabled)
    (;events,trace,hits)
end

function repeat_transfer(series,root,tables,out)
    mkdir(out)
    for n in (254,292)
        continuum,field,dt,cfg,data,hydro,initial=transport_initial(series,root,tables,n)
        model=Moving.model(hydro,continuum)
        state=merge(field,initial)
        lines=Lines.H2Coupling(data,length(model.mass))
        run(enabled)=measure_transfer(model,state,lines,cfg,dt,enabled)
        # Compile both paths before comparing time. Transfer normally
        # starts from a Boltzmann guess, never the previous output.
        if n==254
            run(false)
            run(true)
        end
        ref=nothing
        for (seq,enabled) in enumerate(n==254 ? (true,false) : (false,true,true,false))
            GC.gc()
            timed=@timed run(enabled)
            (;events,trace,hits)=timed.value
            if isnothing(ref)
                ref=(events,trace)
            else
                @assert isequal(ref,(events,trace))
            end
            @assert enabled || isempty(hits)
            @assert (n==292 && enabled) == !isempty(hits)
            row=(;n,seq,enabled,passes=length(events),calls=length(events)-length(hits),
                 bins=sum(x.stats.bins for x in events if x.pass ∉ hits),
                 timed.time,timed.bytes,timed.compile_time)
            Experiment.append_row(joinpath(out,"timings.csv"),row)
            println(row)
            flush(stdout)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && repeat_transfer(ARGS...)
