function search_projection(args...)
    result = probe(args...)
    if check_decreases && isnothing(result)
        path = joinpath(dirname(tracefile[]),"decreases.csv")
        return probe(args...;indices=:decreases,logfile=path,inspect=true)
    end
    result
end

# Evaluated inside newton_solve! in this Julia process only. The ordinary
# Newton and active-set searches already failed. Keep did_cauchy=true
# for the rescue convergence test, Jacobian rebuild and step controller.
const rescue = """
if Main.try_project[] && Main.last_column[]>0 && Main.basis_mask[]==nk.floor_mask
    projection = Main.search_projection(st,old,nk,cfg,bc,L,sc_it,dt,θ,it,δ_zero,trace_x_weight,
                            underflow_guard,u_grid_prescribed,tpre_it,row_mer,w_row,merit0)
    if projection !== nothing
        α = projection.alpha
        copyto!(nk.δ,Main.scratch[].δ)
        merit1 = _trial_merit!(st_try,st,nk,δ_zero,sc_it,old,cfg,bc,L,dt,θ,α,
                                underflow_guard,u_grid_prescribed,tpre_it,row_mer,w_row)
        merit1==projection.merit || error("Different projected merit on reevaluation")
        dmax_acc, _ = _measure_step_dmax(st,nk.δ,w_row,L,trace_x_weight,α,sc_it)
        copyto!(st,st_try)
        accepted = true
        α_acc = α
        merit1_acc = merit1
        break
    end
end
"""
