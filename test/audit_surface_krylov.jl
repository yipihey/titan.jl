# Standalone diagnostic only. Use the same arguments as audit_surface_step.jl.
# Specialize the generic entry point in this process, leaving the production
# implementation and configuration untouched. Time only the original call.
using Titan, LinearAlgebra
import Titan.NewtonKrylov: gmres_solve!, NKWorkspace, jv_ad!

function gmres_solve!(δ, nk::NKWorkspace, st, old, sc, cfg, bc, L, dt, θ, ω; kwargs...)
    before = nk.gmres_total
    elapsed = @elapsed result = invoke(gmres_solve!, Tuple{Vararg{Any,11}},
        δ,nk,st,old,sc,cfg,bc,L,dt,θ,ω; kwargs...)
    reused = get(kwargs,:precond_scale,nothing) !== nothing
    cross = get(kwargs,:row_precond_scale,nothing) !== nothing
    target = get(kwargs,:rtol_override,cfg.solver.gmres_tol)
    work = nk.gmres_total - before
    direct = NaN
    shell = equation = 0
    if result.ok
        # Independent matvec including all unmasked rows. Keep separate
        # scratch and never change the direction, state or floor mask.
        linear = similar(δ)
        jv_ad!(linear,δ,st,old,sc,cfg,bc,L,dt,θ;lresp_mode=3,
            u_grid_prescribed=get(kwargs,:u_grid_prescribed,nothing),
            eos_nuc_pre=get(kwargs,:eos_nuc_pre,nothing))
        linear .= abs.((linear .+ nk.R0) .* nk.ωe)
        initial = norm(nk.R0 .* nk.ωe)
        direct = initial > 0 ? norm(linear)/initial : norm(linear)
        i = argmax(linear)
        shell,equation = fld1(i,L.neqn),mod1(i,L.neqn)
    end
    println("Krylov ",(;dt,θ,reused,cross,assembled=nk.n_band_assem,
            masked=count(nk.floor_mask),work,target,result...,direct,shell,equation,elapsed))
    flush(stdout)
    result
end

include("audit_surface_step.jl")
