import Titan.Trbdf2: _line_snapshot, _with_lines, _held_gas_closed, _correct_thermal_groups!
using Titan.NewtonKrylov: StepCheck
using Titan.Residuals: idx_x, idx_E

# Keep the field used for the last Newton solve. The subsequent transfer
# refreshes the luminosity and cannot reconstruct this field exactly.
const held = Dict{Float64,Any}()
function _line_snapshot(st,old,cfg,bc,L,h,θ::Float64,grid)
    s = invoke(_line_snapshot,Tuple{Vararg{Any,8}},st,old,cfg,bc,L,h,θ,grid)
    if old.lines !== nothing
        held[θ] = (s[:residual],old.lines.field)
    end
    s
end

# Preserve the final check and mask for each held-field solve. The solver
# reuses this scratch at the next stage, so copy before returning.
const checks = Dict{Float64,Any}()
function _correct_thermal_groups!(st,old,nk::NKWorkspace,cfg,bc,L,h,θ,s,status,c::StepCheck)
    original = Tuple{Any,Any,Any,Any,Any,Any,Any,Any,Any,Any,StepCheck}
    result = invoke(_correct_thermal_groups!,original,st,old,nk,cfg,bc,L,h,θ,s,status,c)
    after,last = isnothing(result) ? (s,status) : result
    held[θ] = (after[:residual],old.lines.field)
    checks[θ] = (;rows=after[:residual],check=deepcopy(c),mask=copy(nk.floor_mask),last)
    result
end

function correct_stage!(st,old,cfg,bc,L,h,θ,field,s,expected)
    s.closed && return "already_closed"
    guard = get(checks,θ,nothing)
    (isnothing(guard) || guard.rows!==expected) && return "missing_check"
    scratch = (;floor_mask=guard.mask,R_try=similar(guard.rows))
    # Candidate snapshots must not replace the archived stage in a
    # later comparison using a different finite-difference stencil.
    saved = held[θ]
    result = try
        _correct_thermal_groups!(st,_with_lines(old,field,st.nz),scratch,
            cfg,bc,L,h,θ,s.snapshot,guard.last,guard.check)
    finally
        held[θ] = saved
    end
    isnothing(result) ? "rejected" : "corrected"
end

function inspect_stage(st,old,cfg,bc,L,h,θ,field)
    with_lines = _with_lines(old,field,st.nz)
    s = invoke(_line_snapshot,Tuple{Vararg{Any,8}},st,with_lines,cfg,bc,L,h,θ,nothing)
    rows = s[:residual]
    closed = _held_gas_closed(s,L,h,cfg.solver.newton_tol)
    data = map(1:st.nz) do k
        off = (k-1)*L.neqn
        rad = sum(rows[off+idx_E(L,g)] for g in 1:L.ng)
        gas = rows[off+L.it]-(s[:rad_therm][k] ? rad : 0.)
        scale = s[:dm][k]*s[:cs][k]^2
        dx(i) = rows[off+idx_x(L,i)]*h/s[:dm][k]
        (;k,gas_erg=gas*h,continuum_erg=rad*h,scale,thermal=s[:rad_therm][k],
          Hp=dx(P.I_HP),HeP=dx(P.I_HEP),HePP=dx(P.I_HEPP),Dp=dx(P.I_DP),
          H2=dx(I_H2),HD=dx(P.I_HD))
    end
    (;data,rows,closed,snapshot=s)
end
