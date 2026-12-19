# Resolve the group-2 line term with the archived material inputs.
include("../scripts/cloud_surface.jl")
include("../scripts/cloud_gas_rows.jl")
include("atomic_replay.jl")
include("atomic_products.jl")
using LinearAlgebra: BLAS
using Titan.Constants: L_SUN

function optical_lines(lit,root,events,out;observe=nothing)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    @assert cfg.solver.compensated_atomic_lines && cfg.radiation.compensated_exchange
    replay_tables(lit,cfg)
    rows=readlines(events)
    @assert first(split(rows[1],','),8)==["event","step","days","shock","L46","L58","L65","shell"]
    shells=Dict{Int,Int}()
    for line in rows[2:end]
        fields=split(line,',')
        step,k=parse(Int,fields[2]),parse(Int,fields[8])
        @assert get!(shells,step,k)==k
    end
    steps=sort!(collect(keys(shells)))
    trial_replay(root,pin,out,steps,maximum(values(shells));ir_snapshot=true) do st,model,bc,L,sink
        @assert L.ng==6 && cfg==model
        w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        k=shells[st.step]
        x,E=atomic_inputs(w,st,cfg,sink,k,1.)
        @assert E==st.E[:,k] && w.E_lo==st.E_lo
        r=atom_solution(x,E,cfg.radiation.edges_ev)
        g=2
        # Check the exact two operations used by the residual. The
        # subsequent per-line replay uses both energy words directly.
        high=atomic_products(x,r,g,E[g],_Wide(E[g]))
        tail=st.E_lo[g,k]
        slope=w.cr_trips[k].line_slope[g]
        @assert high+slope*tail==w.Λ_line[g,k]
        direct=atomic_products((;x...,theta=1.,band=g),r,g,E[g],_Wide(E[g],tail);
                               out=joinpath(out,"$(st.step).csv"))
        Experiment.append_row(joinpath(out,"summary.csv"),
            (;st.step,k,volume=w.dVθ[k],temperature=x.T,energy=E[g],tail,
              high,slope,direct,lines=w.Λ_line[g,k]*w.dVθ[k]/L_SUN))
        isnothing(observe) || observe(out,st.step,x,E,r)
    end
    verify_cloud_inputs(root,pin,steps)
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_reader()
    Base.invokelatest(optical_lines,ARGS...)
end
