# Test the restricted LW moment equations on the original, failed proposal.
include("native_paired_stage.jl")
using Titan.Constants: C_LIGHT
using Titan.Residuals: idx_E, _resid_ws
using ForwardDiff: value
include("../scripts/stream_lw_block.jl")
include("../scripts/stream_lw_response.jl")
include("../scripts/stream_lw_midpoint.jl")

struct Captured <: Exception end
const snapshot=Ref{Any}()

function capture(body)
    marker = "for it in 1:maxit"
    @assert count(marker,body)==1
    replace(paired_search(body),marker=>marker*"""

    if it==5
        Main.snapshot[] = (;st=copy(st),old=deepcopy(old),grid=u_grid_prescribed,dt,theta=θ,cfg,bc)
        throw(Main.Captured())
    end
    """)
end

function captured(root,lit,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    try
        replay(root,lit,out,"step","134")
    catch err
        err isa Captured || rethrow()
    end
    x = snapshot[]
    @assert length(corrections)==4 && last(corrections).gmres_total==169
    println(last(corrections))
    flush(stdout)
    x
end

function experiment(root,lit,out)
    x=captured(root,lit,out)
    serialize(joinpath(out,"scratch.jls"),x)
    a = lw_probe(x,x.cfg,x.bc,1,mkdir(joinpath(out,"direct")),x.cfg.solver.newton_max_iter,Val(:response))
    y,shift = shifted_stage(x,x.cfg)
    b = lw_probe(y,x.cfg,x.bc,1,mkdir(joinpath(out,"mid")),x.cfg.solver.newton_max_iter,Val(:response))
    for k in 1:x.st.nz
        Experiment.append_row(joinpath(out,"endpoint.csv"),(;k,start=x.old.E[3,k],energy=x.st.E[3,k],
            direct=a.st.E[3,k],mid=b.st.E[3,k]-shift[k],flux=b.st.F[3,k+1]))
    end
    inspect_block(x,out)
end

function inspect_block(x,out)
    (;st,cfg,bc)=x
    L=Experiment.check_layout(st,cfg)
    n=st.nz
    rows=lw_rows(st,x,cfg,bc,L)
    w=_resid_ws(Float64,n,L.ng,L.ns,st.nnuc)
    for k in 1:n
        optical=w.chi_m[3,k]*w.dθ[k]*(w.rθ[k+1]-w.rθ[k])
        Experiment.append_row(joinpath(out,"profile.csv"),(;k,r=w.rθ[k+1],optical,
            h=w.h_edd[3,k+1],f=w.f_edd[3,k],energy=w.Eθ[3,k],flux=w.Fθ[3,k+1],
            scatter=w.sig_s_m[3,k],absorb=w.kap_E[3,k],emit=w.emiss[3,k],
            line=w.Λ_line[3,k],rho=w.dθ[k],T=w.Tθ[k],velocity=w.uθ[k+1]))
    end
    local_J=lw_system(st,x,cfg,bc,L,true)
    fast=lw_system(st,x,cfg,bc,L,Val(:response))
    full=lw_system(st,x,cfg,bc,L,false)
    scale=vec(sum(abs,full.J;dims=2))
    for (method,b) in ((:lagged,local_J),(:response,fast),(:full,full))
        J=b.J./scale
        rhs=-rows.rows[b.indices]./scale
        d=J\rhs
        energy=b.energy.*(1 .+ view(d,1:n))
        row=(;method,err=maximum(abs,(b.J.-full.J)./scale),condition=cond(J),
             defect=maximum(abs,J*d-rhs),centre=energy[1],negative=count(<=(0),energy))
        println(row)
        flush(stdout)
        Experiment.append_row(joinpath(out,"matrix.csv"),row)
    end
    prior=copy(st)
    prior.E[3,:]=x.old.E[3,:]
    prior.F[3,:]=x.old.F[3,:]
    lw_probe((;x...,st=prior),cfg,bc,1,mkdir(joinpath(out,"prior")),cfg.solver.newton_max_iter,Val(:response))
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_observer(ARGS[1];transform=capture)
    Base.invokelatest(experiment,ARGS...)
end
