# Observe Newton exits and held H₂ gas checks on an unchanged solver replay.
include("probe_cloud_growth.jl")
include("../scripts/verified_cloud.jl")
using Titan.Residuals: idx_E

const exits=NamedTuple[]
const checks=NamedTuple[]
const worst=Ref((index=0,shell=0,row=0,value=0.0))

function locate(index,L,value)
    worst[]=(;index,shell=cld(index,L.neqn),row=index==0 ? 0 : mod1(index,L.neqn),value)
end

function thermal_rows(sink,L,dt,tol)
    @assert L.ng==6
    combined=sink[:rad_therm]
    rows=sink[:residual]
    for k in eachindex(sink[:dm])
        offset=(k-1)*L.neqn
        temperature=rows[offset+L.it]
        groups=ntuple(g->rows[offset+idx_E(L,g)],6)
        gas=combined[k] ? temperature-sum(rows[offset+idx_E(L,g)] for g in 1:L.ng) : temperature
        acoustic=sink[:dm][k]*sink[:cs][k]^2
        push!(checks,(;call=length(calls),k,combined=combined[k],acoustic,temperature,
                      NamedTuple{(:g1,:g2,:g3,:g4,:g5,:g6)}(groups)...,
                      gas,passed=abs(gas)*dt<=tol*acoustic))
    end
end

function instrument_retries()
    solver=joinpath(pkgdir(Titan),"src","solver")
    file=joinpath(solver,"NewtonKrylov.jl")
    @assert Experiment.digest(file)=="d4c8e4f69629a15c9d193895eb62b9e161a439335c2154c70973e242ca71402c"
    lines=readlines(file)
    # Record the largest pre-correction merit term at each linear solve.
    # A failure before any complete residual evaluation has no location.
    for i in 292:1182
        if occursin("return (converged =",lines[i])
            lines[i]="push!(Main.exits,(;call=length(Main.calls)+1,line=$i,Main.worst[]...))\n"*lines[i]
        end
    end
    body=join(lines[292:1182],"\n")
    key="v > trueres && (trueres = v)"
    @assert count(key,body)==1
    body=replace(body,"trueres = Inf\n    ncauchy"=>"trueres = Inf\n    Main.locate(0,L,0.)\n    ncauchy",
        "trueres = 0.0\n            @inbounds"=>"trueres = 0.0\n            Main.locate(0,L,0.)\n            @inbounds",
        key=>"if v > trueres; trueres = v; Main.locate(idx,L,v); end")
    Base.include_string(Titan.NewtonKrylov,body,file)
    trace_calls(solver;measure=true)
end

function probe(root,lit,out,start,stop)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && start<stop
    pin=joinpath(root,"pin","prefix.sha256")
    verify_cloud_inputs(root,pin,start,stop)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    st=archived_cloud_state(root,cfg,start)
    tables=Experiment.H2Inputs.load(lit)
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    prob=(;st,cfg,bc)
    mkdir(out)
    mkdir(joinpath(out,"ck"))
    Experiment.initialize(out,prob)
    L=Experiment.check_layout(st,cfg)
    Experiment.append_row(joinpath(out,"layout.csv"),(;L.neqn,L.it,L.id,L.iu,L.iw,
        g1=idx_E(L,1),g6=idx_E(L,6),L.ix0,L.iy0))
    lines=Experiment.H2Coupling(tables,st.nz)
    Experiment.run(out,prob,stop-start,5400.,1,1,3.15576e14;lines)
    for (file,data) in (("calls",calls),("exits",exits),("checks",checks))
        for row in data
            Experiment.append_row(joinpath(out,file*".csv"),row)
        end
    end
    @assert st.step==stop && length(exits)==length(calls)
    verify_cloud_inputs(root,pin,start,stop)
end

length(ARGS)==5 || error("Expected SLICE TABLES OUT START STOP")
instrument_retries()
Base.invokelatest(probe,ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
