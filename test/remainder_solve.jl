# Test the best local correction that preserves every rounded group
# energy. Only remainders enter the search. Never install a failed trial.
import Titan.Trbdf2 as TRLow
const audits=NamedTuple[]

function tail_root(hi,lo,shift)
    target=lo+shift
    hi+target==hi && return target
    # Midpoints with the neighbours delimit all tails rounding back to hi.
    # At a tie, take the nearest interior tail if hi has an odd significand.
    limit=shift>0 ? (nextfloat(hi)-hi)/2 : (prevfloat(hi)-hi)/2
    hi+limit==hi ? limit : (shift>0 ? prevfloat(limit) : nextfloat(limit))
end

function low_solve(st,old,nk,cfg,bc,L,dt,theta,before,status)
    check=nk.step_check
    same=(before,status)
    check===nothing && return same
    @assert cfg.radiation.compensated_exchange && size(st.E_lo)==size(st.E)
    check.combined==before[:rad_therm] || return same
    tol=cfg.solver.newton_tol
    room=tol-status.dmax
    room>0 || return same
    trial=copy(st)
    change=0.
    count=limited=0
    for k in 1:st.nz
        check.combined[k] || continue
        storage=TRLow.zone_volume(st.r[k],st.r[k+1],true)/dt
        for g in 1:L.ng
            i=(k-1)*L.neqn+idx_E(L,g)
            nk.floor_mask[i] && continue
            slope=TRLow._group_slope(storage,theta,before[:dm][k],before[:kap_E][g,k])
            hi,lo=st.E[g,k],st.E_lo[g,k]
            0<hi<Inf && 0<slope<Inf || continue
            @assert hi+lo==hi
            shift=-before[:residual][i]/slope
            isfinite(shift) || continue
            tail=tail_root(hi,lo,shift)
            @assert hi+tail==hi
            size_rel=abs(tail-lo)/hi
            0<size_rel<=room || continue
            trial.E_lo[g,k]=tail
            count+=1
            limited+=Int(tail!=lo+shift)
            change=max(change,size_rel)
        end
    end
    0<change && status.dmax+change<=tol || return same
    after=TRLow._line_snapshot(trial,old,cfg,bc,L,dt,theta,nothing)
    @assert after[:rad_therm]==before[:rad_therm]
    @assert isequal(TRLow._transfer_inputs(before,cfg,bc),TRLow._transfer_inputs(after,cfg,bc))
    gross(s)=TRLow._radiation_residual_sum(s[:residual],L,st.nz)
    closed=TRLow._held_gas_closed(after,L,dt,tol)
    candidate=closed ? TRLow._check_thermal_trial!(st,trial,nk,cfg,L,dt,before,status,check,after,change) : nothing
    push!(audits,(;dt,theta,count,limited,change,closed,installed=candidate!==nothing,
                  before=gross(before),after=gross(after)))
    isnothing(candidate) ? same : candidate
end
