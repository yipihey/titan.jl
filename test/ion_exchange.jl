include("ion_early.jl")
include(joinpath(dirname(Base.active_project()),"scripts/ion_exchange.jl"))
import .IonExchange as Exchange
using Titan.MultigroupOpacity: get_opacity_table

function single_exchange(x,cols,s,ot,ng,k,n,dt,N,out,budget,retry)
    E=x.E
    gas=s
    for i in 1:N
        a=merge(x,(;E,interval=(dt/N,cols[4],x.interval[3])))
        result=try
            Exchange.advance(a,cols[1:3],gas,ot,ng;budget=budget/N,retry)
        catch err
            err isa MolecularInventory.NoConvergence || rethrow()
            Experiment.append_row(joinpath(out,"failures.csv"),(;step=n,k,N,i,err.row,err.error,err.reason))
            println((n,k,N,i,err))
            flush(stdout)
            return
        end
        r=result.r
        key=(;step=n,k,N,i,dt=dt/N)
        for g in eachindex(E)
            Experiment.append_row(joinpath(out,"groups.csv"),
                (;key...,g,old=E[g],new=r.E[g],emission=r.emitted[g],
                    absorption=r.absorbed[g],lines=r.lines[g]))
        end
        gas=result.state
        E=result.E
        work=retry ? (;retry=Int(result.retried)) : NamedTuple()
        Experiment.append_row(joinpath(out,"gas.csv"),
            (;key...,s.rho,T0=s.T,e0=s.energy,gas.T,gas.energy,gas.pressure,r.iter,work...,
            defect=maximum(abs,r.defects),NamedTuple{TR.SPECIES}(Tuple(gas.z))...))
    end
    println((n,k,N,gas.T,gas.energy))
    flush(stdout)
end

function collision(series,root,tables,out,steps,levels,zones,mode)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    retry=mode!="plain"
    budget=retry ? parse(Float64,mode) : 0.
    mkdir(out)
    contract=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    data=Experiment.H2Inputs.load(tables)
    for n in steps
        a,b=[native_trial(early_segment(series,j),j,contract) for j in (n,n+1)]
        model,state=model_setup(root,a)
        cfg=a.cfg
        @assert cfg.microphysics.include_h2_ali && cfg.microphysics.h2_tables_sha256==data.source_sha256
        Experiment.CIAInputs.prepare(tables,cfg,data)
        G=a.st.ngroups
        ot=get_opacity_table(G,cfg.radiation.edges_ev,cfg.microphysics.cia_tables_sha256)
        columns=Flow.columns(state.gas,diff(state.r))
        for k in zones, N in levels
            @assert 0<=budget<=cfg.solver.h2_coupling_tol
            single_exchange(model.cells[k],columns[k],state.gas[k],ot,Val(G),k,n,b.st.dt,N,out,budget,retry)
        end
    end
end

numbers(s)=parse.(Int,split(s,","))
abspath(PROGRAM_FILE)==(@__FILE__) && collision(ARGS[1:4]...,numbers.(ARGS[5:7])...,ARGS[8])
