"""
Clean top-level simulation driver `run!` for Titan.jl v2.

Zero global state: takes `(state, cfg, bc)` explicitly, runs to `t_stop` or `max_steps`,
handles optional HDF5 checkpointing and user callbacks cleanly.
"""
module Driver

using Printf
using ..Config: TitanConfig, validate_config
using ..State: SimState
using ..IO: save_checkpoint
using ..Residuals: BoundarySpec, EqLayout
using ..NewtonKrylov: NKWorkspace
using ..Trbdf2: advance_step!, H2Coupling

"""
Run `st` forward in time under `cfg` and `bc` until `st.time >= cfg.solver.t_stop` or
`steps_taken >= cfg.solver.max_steps`.

Returns `(reason::Symbol, steps_taken::Int)`.
"""
function run!(st::SimState, cfg::TitanConfig, bc::BoundarySpec;
              on_step = nothing, lines::Union{Nothing,H2Coupling} = nothing,
              checkpoint_dir::Union{Nothing,String} = nothing,
              verbose::Bool = false)
    validate_config(cfg)
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn, st.nz + 1; max_gmres = cfg.solver.gmres_max_iter)

    steps_taken = 0
    while steps_taken < cfg.solver.max_steps && st.time < cfg.solver.t_stop - 1e-14 * max(1.0, cfg.solver.t_stop)
        rem = cfg.solver.t_stop - st.time
        res = advance_step!(st, nk, cfg, bc, L; dt_cap = rem, lines)
        if !res.ok
            verbose && @printf("Step failed at step=%d t=%.6e dt=%.3e (%s)\n",
                               st.step, st.time, res.dt_used, res.mode)
            return (res.mode, steps_taken)
        end
        steps_taken += 1
        if verbose && (steps_taken == 1 || steps_taken % cfg.output.print_every == 0)
            @printf("step %5d  t=%.6e  dt=%.3e  mode=%-11s  nit=%2d  err=%.2e\n",
                    st.step, st.time, res.dt_used, res.mode, res.niters, res.err_est)
        end
        if checkpoint_dir !== nothing && cfg.output.checkpoint_every > 0 &&
           st.step % cfg.output.checkpoint_every == 0
            save_checkpoint(joinpath(checkpoint_dir, @sprintf("ck_%07d.h5", st.step)), st, cfg)
        end
        on_step === nothing || on_step(st, res)
    end
    reason = st.time >= cfg.solver.t_stop - 1e-14 * max(1.0, cfg.solver.t_stop) ? :t_stop : :max_steps
    return (reason, steps_taken)
end

export run!

end # module Driver
