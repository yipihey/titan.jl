"""
Nonlocal part of one radiation group's Jacobian at a material state.

Columns of `derivative` are fractional group energy increments, one per
cell. Rows are the unscaled cell energy equations followed by all face
flux equations, including both boundaries. Only supply the contribution
omitted by the frozen angular factors in the band assembly.
"""
struct AngularResponse
    group::Int
    derivative::Matrix{Float64}
end

# B is the factored band, U inserts the group rows, and V selects its
# energy variables. Store only S = I + V B⁻¹ U D. Keeping B⁻¹ U D itself
# would multiply storage by the number of unknowns per mesh block.
function _angular_factor(nk::NKWorkspace, L::EqLayout, response::AngularResponse)
    g, D = response.group, response.derivative
    n = nk.nb - 1
    1 <= g <= L.ng || throw(ArgumentError("radiation group outside equation layout"))
    nk.neqn == L.neqn && size(D) == (2n + 1, n) ||
        throw(DimensionMismatch("angular response must match the band layout and mesh"))
    cells = idx_E(L, g):L.neqn:(n * L.neqn)
    faces = idx_F(L, g):L.neqn:nk.n
    rows = vcat(cells, faces)
    # A projected equation is no longer the one differentiated in D.
    # Singular or nonfinite auxiliary systems leave the usual band in use.
    (any(view(nk.floor_mask, rows)) || !all(isfinite, D)) && return nothing
    S = Matrix{Float64}(undef, n, n)
    rhs = nk.w
    z = view(nk.Z, :, 1)
    fill!(rhs, 0.0)
    for j in 1:n
        copyto!(view(rhs, rows), view(D, :, j))
        solve!(z, nk.penta, rhs)
        copyto!(view(S, :, j), view(z, cells))
        S[j, j] += 1.0
    end
    all(isfinite, S) || return nothing
    factor = lu!(S; check=false)
    issuccess(factor) && all(isfinite, S) || return nothing
    return (; D, rows, cells, factor, q=Vector{Float64}(undef, n),
            product=Vector{Float64}(undef, 2n + 1))
end

# Starting with z = B⁻¹b, apply the Woodbury correction. One additional
# band solve per Krylov vector permits O(n²) storage independent of block
# size. Reuse the GMRES output before it is filled by back substitution.
function _correct_angular!(z, nk::NKWorkspace, tmp, angular)
    copyto!(angular.q, view(z, angular.cells))
    ldiv!(angular.factor, angular.q)
    mul!(angular.product, angular.D, angular.q)
    fill!(nk.w, 0.0)
    copyto!(view(nk.w, angular.rows), angular.product)
    solve!(tmp, nk.penta, nk.w)
    z .-= tmp
    return z
end
