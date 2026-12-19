# Shared exact treatment of the u (momentum) rows of nkcheck at the exact (homologous) collapse state, where the tensor AV is
# C0 but not C1 (active set div<0 && dudr<0 flips by round-off).  Included by test_production_gates.jl (D1 i) and test_phase4.jl.
#  invariant zones: AV indicator identical at the base state and at every state the nkcheck FD ladder evaluates (hook Residuals.AV_ACTIVE_LOG)
#  set A: u rows (nodes 2..nz) with both adjacent zones invariant -> plain nkcheck row_err
#  set B: remaining u rows -> nkcheck with the indicator frozen at its base value (hook Residuals.AV_FREEZE), AD J.v vs FD J.v
# Returns (; chk, setA, setB, eA, eB, nladder, worst_nonu, edge) ; edge = row_err of u rows at nodes 1 and nz+1 (not in A or B).
using Titan.Residuals, Titan.NewtonKrylov, Titan.State
function nkcheck_av_sets(st, cfg, bc, dt, θ; fixed_dofs = Int[])
    L = EqLayout(cfg); nz = st.nz; n = L.neqn * (nz + 1); old = build_old_stage(st, cfg)
    urow(j) = (j - 1) * L.neqn + L.iu
    try
        Residuals.AV_ACTIVE_LOG[] = Vector{Bool}[]
        residual!(zeros(n), zeros(n), st, old, compute_scales(st, cfg), cfg, bc, L, dt, θ)
        base_act = copy(Residuals.AV_ACTIVE_LOG[][1])
        Residuals.AV_ACTIVE_LOG[] = Vector{Bool}[]
        chk = nkcheck(st, old, cfg, bc, dt, θ; fixed_dofs)
        ladder = Residuals.AV_ACTIVE_LOG[]
        invariant = [all(a[k] == base_act[k] for a in ladder) for k in 1:nz]
        Residuals.AV_ACTIVE_LOG[] = nothing
        setA = [j for j in 2:nz if invariant[j - 1] && invariant[j]]
        setB = [j for j in 2:nz if !(invariant[j - 1] && invariant[j])]
        eA = [chk.row_err[urow(j)] for j in setA]
        Residuals.AV_FREEZE[] = base_act
        chkF = nkcheck(st, old, cfg, bc, dt, θ; fixed_dofs)
        Residuals.AV_FREEZE[] = nothing
        eB = [chkF.row_err[urow(j)] for j in setB]
        worst_nonu = maximum(chk.per_eq_max[eq] for eq in 1:L.neqn if eq != L.iu)
        edge = [chk.row_err[urow(1)], chk.row_err[urow(nz + 1)]]
        return (; chk, setA, setB, eA, eB, nladder = length(ladder), worst_nonu, edge)
    finally
        Residuals.AV_ACTIVE_LOG[] = nothing; Residuals.AV_FREEZE[] = nothing
    end
end
