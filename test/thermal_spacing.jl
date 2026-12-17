# Single-stage diagnostics, reading only trusted temporary trial copies
# written locally by thermal_retry_trace.jl with the same Julia and solver.
using Titan
using Titan.Constants: C_LIGHT
using Titan.Residuals: idx_E, _resid_ws
using Titan.Trbdf2: _line_snapshot
using Serialization: deserialize
using LinearAlgebra: BLAS
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/replay_tables.jl")

function thermal_terms(x,st,call,shift=0,band=0,zone=0)
    (;old,cfg,bc,L,dt,theta)=x
    s=_line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    rows=s[:residual]
    if iszero(shift)
        @assert rows==x.corrected
    end
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert w.dmθ==s[:dm] && w.kap_E==s[:kap_E] && w.emiss==s[:emiss]
    worst=0.
    peak=0
    terms=NamedTuple[]
    for k in 1:st.nz
        s[:rad_therm][k] || continue
        off=(k-1)*L.neqn
        row(g)=rows[off+idx_E(L,g)]
        temperature=rows[off+L.it]
        gas=temperature-sum(row(g) for g in 1:L.ng)
        dm=w.dmθ[k]
        acoustic=dm*w.csθ[k]^2
        ratio=abs(gas)*dt/acoustic/cfg.solver.newton_tol
        if ratio>worst
            peak,worst=k,ratio
        end
        !iszero(shift) && k!=zone && continue
        for g in 1:L.ng
            energy=st.E[g,k]
            prior=old.E[g,k]
            mean=w.Eθ[g,k]
            @assert mean==theta*energy+(1-theta)*prior
            opacity=w.kap_E[g,k]
            emiss=w.emiss[g,k]
            loss=w.Λ_line[g,k]
            volume=w.dVθ[k]
            exchange=(C_LIGHT*opacity*mean-emiss)*dm-loss*volume
            push!(terms,(;call,band,shift,k,g,dt,theta,dm,volume,acoustic,temperature,gas,
                         energy,prior,mean,opacity,emiss,loss,exchange,residual=row(g)))
        end
    end
    @assert peak>0
    (;terms,peak,worst)
end

function write_terms(io,rows)
    for r in rows
        position(io)==0 && println(io,join(keys(r),","))
        println(io,join(values(r),","))
    end
end

function spacing(io,x,call)
    baseline=thermal_terms(x,x.trial,call)
    write_terms(io,baseline.terms)
    println("call ",call," shell ",baseline.peak," ratio ",baseline.worst)
    flush(stdout)
    # Probe one shell, one band at a time. Two neighboring endpoints can
    # share a rounded trapezoidal mean. Include the next spacing as well.
    if call==1
        k=baseline.peak
        for g in 1:x.L.ng, shift in (-2,-1,1,2)
            st=copy(x.trial)
            st.E[g,k]=nextfloat(st.E[g,k],shift)
            @assert st.E[g,k]>0 && st.E[g,k]!=x.trial.E[g,k]
            write_terms(io,thermal_terms(x,st,call,shift,g,k).terms)
        end
    end
end

function measure(lit,root,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && !ispath(out)
    replay_tables(lit,root)
    open(out,"w") do io
        for i in 1:30
            spacing(io,deserialize(joinpath(root,"call-$i.jls")),i)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && measure(ARGS...)
