# Recompute the physical stage rows with the very same held line field.
# This costs an extra residual evaluation, never another line transfer.
function check_held_gas(st,old,cfg,bc,L,dt,theta,grid,it,site)
    inner_active(st) || return true
    old.lines === nothing && error("Missing held field")
    sink=Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,theta,grid)
    gas=stage_gas(st,sink,L,cfg,dt)
    isfinite(gas.ratio) || error("Nonfinite held gas error")
    limit=cfg.solver.h2_coupling_tol
    pass=gas.ratio<=limit
    Experiment.append_row(joinpath(dirname(tracefile[]),"held.csv"),
        (;step=st.step+1,solve=solve_number[],dt,theta,it,site,gas...,limit,pass))
    pass
end

# Keep the original scale if it is stricter. At a weighted residual
# of newton_tol this scale corresponds to the acoustic energy test.
# Freeze at this iterate for the line search. Combined energy rows
# need the explicit decomposition in check_held_gas instead.
function gas_merit!(scale,st,old,cfg,bc,L,dt,theta,grid,therm)
    inner_active(st) || return
    sink=Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,theta,grid)
    dm,cs=sink[:dm],sink[:cs]
    ratio=cfg.solver.h2_coupling_tol/cfg.solver.newton_tol
    for k in 1:st.nz
        therm[k] && continue
        j=(k-1)*L.neqn+L.it
        rate=dm[k]*cs[k]^2/dt*ratio
        0<rate<Inf || error("Invalid acoustic power scale")
        scale[j]=min(scale[j]>0 ? scale[j] : 1.,rate)
    end
end

function gas_hooks(body)
    isempty(gas_mode) && return body
    test="if _admissible_convection(st, L, cfg, sc_it, tol)"
    count(test,body)==2 || error("Unexpected Newton exits")
    sites=(:stalled,:correction)
    for (site,r) in reverse(collect(zip(sites,findall(test,body))))
        hook=" && Main.check_held_gas(st,old,cfg,bc,L,dt,θ,u_grid_prescribed,it,:$site)"
        body=body[1:last(r)]*hook*body[nextind(body,last(r)):end]
    end
    if gas_mode=="--gas-merit"
        marker="            trueres = 0.0"
        count(marker,body)==1 || error("Unexpected residual scaling")
        hook="            Main.gas_merit!(row_mer,st,old,cfg,bc,L,dt,θ,u_grid_prescribed,sc_it.rad_therm)\n"
        body=replace(body,marker=>hook*marker)
    end
    body
end
