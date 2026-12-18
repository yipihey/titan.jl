# Offline ledger reconstruction from saved, validated stages only.
include("../scripts/cloud_refined_balance.jl")
using LinearAlgebra: BLAS

function record_partition(out,id,a,s,b,cfg,bc,L,r,cells)
    (;t,u,row) = partition_step(out,id,a,s,b,cfg,bc,L,r,cells;binding_work=true)
    d1,d2 = (1+B_BDF)*(GAMMA*b.dt),C2*b.dt
    for k in 1:a.nz
        shell = (;id...,k,tr_mass=t.mass[k],bdf_mass=u.mass[k],
            tr_cs=t.cs[k],bdf_cs=u.cs[k],tr_limit=cfg.solver.newton_tol*(1+B_BDF)*t.mass[k]*t.cs[k]^2,
            bdf_limit=cfg.solver.newton_tol*u.mass[k]*u.cs[k]^2,
            tr_combined=Int(t.therm[k]),bdf_combined=Int(u.therm[k]),
            tr_flux_g=d1*t.flux[k+1],bdf_flux_g=d2*u.flux[k+1])
        Experiment.append_row(joinpath(out,"scales.csv"),shell)
        for g in 1:L.ng
            Experiment.append_row(joinpath(out,"groups.csv"),(;id...,k,g,tr=t.continuum[g,k],
                bdf=u.continuum[g,k],storage=t.stored[g,k]+u.stored[g,k],
                change=zone_volume(b.r[k],b.r[k+1],true)*group_change(a,b,k,g)))
        end
    end
    row
end

function hot_ledger(lit,root,initial,reference,stages,out,levels)
    start,cfg = Titan.load_checkpoint(initial)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    @assert cfg.hydro.compatible_gravity_work && cfg.hydro.gravity==:newtonian
    @assert cfg.mesh.mode==:eulerian && cfg.radiation.compensated_exchange
    @assert bc.outer_kind==:inflow && start.nz==101 && start.step==706
    L = Experiment.check_layout(start,cfg)
    replay_tables(lit,cfg)
    mkdir(out)
    for bins in levels
        dir = joinpath(stages,string(bins))
        function sample(path)
            st,c = Titan.load_checkpoint(path)
            @assert c==cfg && start.r==st.r
            st
        end
        a = start
        energy = numeric_table(joinpath(dir,"stage-energy.csv"))
        thermal = numeric_table(joinpath(dir,"thermal.csv"))
        @assert length(energy)==bins && length(thermal)==bins*a.nz
        for (seq,r) in enumerate(energy)
            step = start.step+seq
            @assert (r.step,r.bins,r.seq,r.bin)==(707,bins,seq,seq)
            b = sample(joinpath(reference,string(bins),"trial-$step.h5"))
            s = sample(joinpath(dir,"tr-only-$seq.h5"))
            @assert b.step==step && b.dt==r.dt_used && _clock(b)==Titan.State.clock_after(_clock(a)...,b.dt)
            @assert _clock(b)==Titan.State.clock_after(_clock(start)...,start.dt_next*(seq/bins))
            id = (;step=707,bins,seq)
            cells = view(thermal,(seq-1)*a.nz+1:seq*a.nz)
            row = record_partition(out,id,a,s,b,cfg,bc,L,r,cells)
            println(row)
            flush(stdout)
            a = b
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    if first(ARGS) in ("--factored","--both","--fixed")
        include("isotope_arithmetic.jl")
        arm = popfirst!(ARGS)
        arm in ("--both","--fixed") && define_reference(;install=true)
        arm in ("--factored","--both") && install_factored()
    end
    Base.invokelatest(hot_ledger,ARGS[1:6]...,parse.(Int,ARGS[7:end]))
end
