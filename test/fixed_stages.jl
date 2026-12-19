"""One TR-BDF2 step of fixed length `dt` through the stage functions (no retries). Returns a NamedTuple."""
function two_stage!(st::SimState, nk, cfg, bc, L, dt::Float64; combine = Trbdf2.combine_bdf2_old, kw...)
    st_n = copy(st); st_g = copy(st)
    old_n = build_old_stage(st_n, cfg)
    cfg.mesh.mode == :lagrangian && (@. st_g.r = st_n.r + st_n.u * (Trbdf2.GAMMA * dt))
    r1 = newton_solve!(st_g, old_n, nk, cfg, bc, L, Trbdf2.GAMMA * dt, 0.5; kw...)
    r1.converged || return (ok = false, why = :stage1, st_n, st_g, old_s = nothing, r1, r2 = nothing)
    copyto!(st, st_g)
    cfg.mesh.mode == :lagrangian && (@. st.r = st_g.r + st_g.u * ((1.0 - Trbdf2.GAMMA) * dt))
    old_s = combine(st_n, st_g, cfg)
    old_s === nothing && return (ok = false, why = :combine, st_n, st_g, old_s, r1, r2 = nothing)
    r2 = newton_solve!(st, old_s, nk, cfg, bc, L, Trbdf2.C2 * dt, 1.0; kw...)
    st.time = st_n.time + dt
    return (ok = r2.converged, why = r2.converged ? :ok : :stage2, st_n, st_g, old_s, r1, r2)
end
