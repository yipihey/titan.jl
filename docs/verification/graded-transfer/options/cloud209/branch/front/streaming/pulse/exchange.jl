# Offline group 2 sources at the optical maxima selected by origin.py.
include(abspath("scripts/experiment.jl"))
include(abspath("scripts/replay_tables.jl"))
using Titan, Printf
using Titan.Constants: C_LIGHT, L_SUN
using Titan.Residuals: build_old_stage, _resid_ws, _group_exchange, idx_E, _face_tie
using Titan.Trbdf2: _line_snapshot

function measure(st,cfg,bc,L,zones,file)
    old = build_old_stage(st,cfg;ir_snapshot=true)
    sink = _line_snapshot(st,old,cfg,bc,L,st.dt_next,1.,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    # No temporal storage term in this diagnostic evaluation.
    w.dVn==old.dV && w.Fθ==st.F && w.Eθ==st.E && w.E_lo==old.ir.energy_lo &&
        w.dθ==st.rho && w.dmθ==sink[:dm] && w.Tθ==st.T || error("Snapshot changed")
    g = 2
    power(i) = w.Aθ[i]*w.Fθ[g,i]
    for k in zones
        mass,volume = w.dmθ[k],w.dVθ[k]
        emission = mass*w.emiss[g,k]
        absorption = mass*C_LIGHT*w.kap_E[g,k]*w.Eθ[g,k]
        continuum = -mass*_group_exchange(w,old,g,k,1.,true)
        lines = w.Λ_line[g,k]*volume
        gain = power(k+1)-power(k)
        # With storage exactly zero, minus the residual is the predicted
        # instantaneous rate of change of the radiation energy in this cell.
        rate = -sink[:residual][(k-1)*L.neqn+idx_E(L,g)]
        transport = continuum+lines-gain-rate
        row = (;st.step,zone=k,st.time,st.time_lo,T=st.T[k],E=st.E[g,k],
               volume,pressure=sink[:p_gas][k],rho=st.rho[k],acoustic=mass*sink[:cs][k]^2,
               inner=power(k)/L_SUN,outer=power(k+1)/L_SUN,
               emission=emission/L_SUN,absorption=absorption/L_SUN,
               continuum=continuum/L_SUN,lines=lines/L_SUN,
               gain=gain/L_SUN,transport=transport/L_SUN,rate=rate/L_SUN,
               outer_tie=_face_tie(w,g,k+1,cfg.radiation),
               extinction=w.chi_m[g,k],kap_E=w.kap_E[g,k],kap_P=w.kap_P[g,k])
        all(isfinite,values(row)) || error("Nonfinite group budget")
        Experiment.append_row(file,row)
    end
end

function audit(tables,root,out,reference=joinpath(dirname(out),"reference"))
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One CPU")
    replay_tables(tables,root)
    (;cfg,bc) = Experiment.restore(root)
    cfg.radiation.compensated_exchange && cfg.mesh.mode==:eulerian &&
        cfg.radiation.edges_ev[1:2]==[0.7551,11.2] || error("Unexpected radiation setup")
    mkdir(out)
    seen = Set{Int}()
    for line in Iterators.drop(eachline(joinpath(@__DIR__,"maxima.csv")),1)
        k,observer,step = parse.(Int,split(line,',')[1:3])
        step in seen && continue
        push!(seen,step)
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        st,c = load_checkpoint(path)
        c==cfg && st.step==step || error("Wrong checkpoint")
        L = Experiment.check_layout(st,cfg)
        # Save both the emitting region and the entire vacuum-test segment.
        measure(st,cfg,bc,L,Iterators.flatten((k-1:k+2,163:169)),joinpath(out,"exchange.csv"))
        Experiment.append_row(joinpath(out,"inputs.csv"),(;step,sha256=Experiment.digest(path)))
    end
    # The final nominal checkpoint was capped at the common target.
    for line in Iterators.drop(eachline(joinpath(@__DIR__,"curves.csv")),1)
        fields = split(line,',')
        first(fields)=="reference" || continue
        step = parse(Int,fields[2])
        path = step==3687 ? joinpath(reference,"step-3687.h5") :
               joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        Experiment.digest(path)==last(fields) || error("Different pulse checkpoint")
        st,c = load_checkpoint(path)
        c==cfg && st.step==step || error("Unmatched pulse state")
        L = Experiment.check_layout(st,cfg)
        measure(st,cfg,bc,L,163:169,joinpath(out,"interval.csv"))
    end
end

audit(ARGS...)
