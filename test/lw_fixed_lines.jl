# Evaluate the proposed arithmetic on exactly the same native stages
# and shell indices as test/shock_transport.jl, without evolving them.
include("central_energy.jl")
include("../scripts/cloud_gas_rows.jl")
include("atomic_replay.jl")
include("atomic_products.jl")
include("lw_compensation.jl")
using Titan.Trbdf2: _group_slope

function inspect_lw(io,flux,mode,n,i,part,st,old,cfg,bc,L,h,θ,weight,anchor,lines,idx;
                    records,folder)
    g=3
    row=popfirst!(records)
    @assert row[1:3]==[n,i,part]
    k=Int(row[4])
    off=(k-1)*L.neqn+idx_E(L,g)
    sink=_line_snapshot(st,old,cfg,bc,L,h,θ,nothing)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert w.dVθ[k]==w.dVn[k]==row[7] && sink[:rad_therm][k]
    high=st.E[g,k]
    low=st.E_lo[g,k]
    @assert high==row[5] && low==row[6]
    V=w.dVθ[k]
    continuous=_group_slope(V/h,θ,w.dmθ[k],w.kap_E[g,k])
    derivative=sink[:line_slope][g,k]
    slope=continuous-θ*V*derivative
    @assert continuous==row[9] && slope==row[10]
    x,E=atomic_inputs(w,st,cfg,sink,k,θ)
    atom=atom_solution(x,E,cfg.radiation.edges_ev)
    Experiment.append_row(joinpath(folder,"atoms.csv"),
        (;n,i,part,k,x...,(Symbol("E",j)=>E[j] for j in eachindex(E))...))
    raw=atom.H.Λ_bb_g[g]+atom.He1.Λ_bb_g[g]+atom.He2.Λ_bb_g[g]
    # Repeat the original product with resolved populations and compare
    # the integrated slope update to a direct two-word evaluation.
    stage=θ*_Wide(high,low)+(1-θ)*_Wide(old.E[g,k],old.ir.energy_lo[g,k])
    tail=Float64(stage-E[g])
    rounded=atomic_products(x,atom,g,E[g],_Wide(E[g]))
    direct=atomic_products((;x...,theta=θ,band=g),atom,g,E[g],stage;
        out=(n,i,part)==(2,1,1) ? joinpath(folder,"lines.csv") : nothing)
    actual=w.Λ_line[g,k]
    @assert rounded+derivative*tail==actual
    base=sink[:residual][off]
    function evaluate(d)
        trial=copy(st)
        v=_Wide(high,low)+(-base/d)
        trial.E[g,k],trial.E_lo[g,k]=v.hi,v.lo
        after=_line_snapshot(trial,old,cfg,bc,L,h,θ,nothing)
        @assert after[:rad_therm]==sink[:rad_therm]
        (v.hi,v.lo,after[:residual][off])
    end
    a,b,post=evaluate(continuous)
    c,d,corrected=evaluate(slope)
    Experiment.append_row(joinpath(folder,"fixed.csv"),
        (;n,i,part,k,V,high,low,mean=E[g],tail,raw,rounded,direct,derivative,actual,
          continuous,slope,base,trial=a,trial_tail=b,post,root=c,root_tail=d,corrected))
end

function measure_lw(lit,root,held,ref,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    target,cfg,bc=verified_replay_context(root,pin,1947:1948)
    @assert cfg.solver.compensated_atomic_lines && cfg.radiation.compensated_exchange
    replay_tables(lit,cfg)
    a=archived_cloud_state(root,cfg,1947)
    records=[parse.(Float64,split(line,',')) for line in readlines(ref)[2:end]]
    mkdir(out)
    for n in (1,2,4,8)
        b=series(nothing,held,"cloud",n,a,cfg,bc;dir=joinpath(held,"bins-$n"),
                 stage_prefix="tr-only-",end_prefix="step-",observe=inspect_lw,
                 records,folder=out)
        @assert _clock(b)==_clock(target) && (n!=1 || isequal(b,target))
        println("Checked group 3 on ",2*n," archived stages")
        flush(stdout)
    end
    @assert isempty(records)
    verify_cloud_inputs(root,pin,1947:1948)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    install_reader()
    compensate_lw()
    Base.invokelatest(measure_lw,ARGS...)
end
