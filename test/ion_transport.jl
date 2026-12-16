include("ion_exchange.jl")
include(joinpath(dirname(Base.active_project()),"scripts/ion_transport.jl"))
import .IonTransport as Transport

function transport_initial(series,root,tables,n)
    contract=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    a,b=[native_trial(early_segment(series,j),j,contract) for j in (n,n+1)]
    m,initial,cfg,data,gasmodel,state=transport_seed(a,root,tables)
    m,initial,b.st.dt,cfg,data,gasmodel,state
end

function transport_seed(a,root,tables)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    data=Experiment.H2Inputs.load(tables)
    gasmodel,state=model_setup(root,a)
    cfg=a.cfg
    @assert cfg.microphysics.include_h2_ali && cfg.microphysics.h2_tables_sha256==data.source_sha256
    Experiment.CIAInputs.prepare(tables,cfg,data)
    ot=get_opacity_table(a.st.ngroups,cfg.radiation.edges_ev,cfg.microphysics.cia_tables_sha256)
    m=Transport.geometry(state.r,gasmodel.cells,ot,cfg.radiation)
    initial=(;state.gas,a.st.E,a.st.F,a.st.ir_lo)
    m,initial,cfg,data,gasmodel,state
end

function save_transport(out,key,r)
    t=r.t
    for (k,s) in enumerate(r.state.gas)
        a=t.states[k]
        Experiment.append_row(joinpath(out,"gas.csv"),(;key...,k,s.rho,s.T,s.energy,s.pressure,ir_lo=t.ir_lo[k],
            NamedTuple{TR.SPECIES}(Tuple(s.z))...))
        for g in 1:Transport.NG
            Experiment.append_row(joinpath(out,"groups.csv"),(;key...,k,g,E=a.E[g],
                emission=a.emitted[g],absorption=a.absorbed[g],lines=a.lines[g],
                chi=a.rates.χ[g],f=t.fac.f[g,k],h=t.fac.h[g,k+1],
                surface=t.fac.outer[g],F=t.F[g,k+1],div=t.div[g,k]))
        end
    end
end

function transport(series,root,tables,out,n,dt,N;tol=1e-8,accelerated=true,allowance=0.,limit=64,polish=false)
    m,state,duration=transport_initial(series,root,tables,n)
    save_initial(out,m,state)
    dt=iszero(dt) ? duration/N : dt
    for i in 1:N
        key=(;n,i,N,dt)
        function observe(a)
            println((;key...,a...))
            flush(stdout)
            Experiment.append_row(joinpath(out,"newton.csv"),(;key...,a...))
        end
        t=@elapsed result=Transport.step(m,state,dt;tol,observer=observe,accelerated,allowance,limit,polish)
        save_transport(out,key,result)
        state=result.state
        println((;t,central=state.gas[1].T,escape=sum(result.t.power[:,end])))
        flush(stdout)
    end
end

function save_initial(out,m,state)
    mkdir(out)
    for (k,s) in enumerate(state.gas)
        Experiment.append_row(joinpath(out,"start.csv"),(;k,s.rho,s.T,s.energy,s.pressure,ir_lo=state.ir_lo[k],
            NamedTuple{TR.SPECIES}(Tuple(s.z))...))
    end
    for g in 1:Transport.NG
        Experiment.append_row(joinpath(out,"bath.csv"),(;g,E=m.bath[g]))
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected SERIES BOUNDARY TABLES OUT STEP")
    n=parse(Int,ARGS[5])
    for (tag,N,allowance) in (("weak",1,1e-6),("mid",1,1e-7),("strict",1,0.),("raw",1,0.),
                              ("half",2,1e-6),("quarter",4,1e-6),("two",2,0.),("four",4,0.),
                              ("eight",8,1e-6))
        transport(ARGS[1:3]...,joinpath(ARGS[4],tag*string(n)),n,0.,N;accelerated=tag!="raw",allowance)
    end
end
