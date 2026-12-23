# Standalone instrumentation for the external Eulerian run without H2 tables.
# Invoke the original, less specific stage method and inspect scratch only.
include("audit_surface_inputs.jl")
using LinearAlgebra, SHA
using Titan.NewtonKrylov: NKWorkspace
using Titan.Residuals: EqLayout
using Titan.Trbdf2: advance_step!
import Titan.Trbdf2: _solve_stage!

function _solve_stage!(lines::Nothing,st,old,nk::NKWorkspace,cfg,bc,L,dt,θ;kwargs...)
    start = nk.gmres_total
    elapsed = @elapsed res = invoke(_solve_stage!,Tuple{Nothing,Vararg{Any,8}},
        lines,st,old,nk,cfg,bc,L,dt,θ;kwargs...)
    # Last saved linearization, not necessarily the final Newton residual.
    peak,k = findmax(abs.(nk.R0 .* nk.ωm))
    shell,eq = divrem(k-1,L.neqn)
    println("Stage ",(;dt,θ,res.converged,res.niters,res.ncauchy,res.trueres,
        gmres=nk.gmres_total-start,assemblies=nk.n_band_assem,reuses=nk.n_band_reuse,
        peak,block=shell+1,row=eq+1,elapsed))
    flush(stdout)
    res
end

function replay(root,first,count)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    bc,snapshot = audit_inputs(root)
    s,cfg = snapshot(first)
    L = EqLayout(cfg)
    @show L cfg.solver s.dt_next
    for k in (0,first)
        println("Source ",k," ",bytes2hex(sha256(read(checkpoint_path(root,k)))))
    end
    nk = NKWorkspace(L.neqn,s.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    for i in 1:count
        n,e = s.ctrl.n_reject_newton,s.ctrl.n_reject_err
        result = advance_step!(s,nk,cfg,bc,L)
        @assert result.ok && s.step==first+i
        println("Step ",(;s.step,s.time,s.time_lo,result.dt_used,result.niters,
            result.err_est,rejN=s.ctrl.n_reject_newton-n,rejE=s.ctrl.n_reject_err-e,
            T=s.T[1],rho=s.rho[1]))
        flush(stdout)
    end
end
replay(ARGS[1],parse(Int,ARGS[2]),parse(Int,ARGS[3]))
