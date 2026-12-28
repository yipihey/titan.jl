"""
Spherical tangent-ray H₂ transfer and statistical equilibrium. The continuum
is prescribed. Its line-free solution is subtracted from the
luminosity and continuum heating so only the effect of the lines is counted.
"""
module H2Lines

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, M_H, TITAN_MAX_SLOTS, titan_slot, titan_pfor
using ..MeshMotion: zone_volume
using ..H2Levels: H2Model, DEFAULT_H2_MODEL, H2Workspace, _collision_energy, H2Tables, downward!, _stationary!

export H2ALIWorkspace, solve_h2_ali!

@inline function _planck_Bnu(ν, T)
    T == 0 && return 0.0
    x = H_PLANCK * ν / (K_BOLTZ * T)
    return (2H_PLANCK * ν^3 / C_LIGHT^2) / expm1(x)
end

struct H2ALIWorkspace
    nz::Int
    nlev::Int
    ntrans::Int
    pops::Matrix{Float64}       # level × shell
    Jbar::Matrix{Float64}       # transition × shell
    Lstar::Matrix{Float64}
    β_eff::Matrix{Float64}      # accumulate directly to retain small escape terms
    J_eff::Matrix{Float64}
    Λ_net::Vector{Float64}      # net energy emitted by lines [erg cm^-3 s^-1]
    Λ_coll::Vector{Float64}
    Λ_cont::Vector{Float64}     # excess absorbed by continuum [erg cm^-3 s^-1]
    luminosity::Vector{Float64} # excess outward power on each face [erg/s]
    h2ws::H2Workspace{Float64}
end

function H2ALIWorkspace(nz::Int, model::H2Model = DEFAULT_H2_MODEL)
    nl,nt = length(model.levels),length(model.transitions)
    H2ALIWorkspace(nz,nl,nt,zeros(nl,nz),zeros(nt,nz),zeros(nt,nz),zeros(nt,nz),
                   zeros(nt,nz),zeros(nz),zeros(nz),zeros(nz),zeros(nz+1),H2Workspace(model))
end

# The path-mean excess also needs a divided difference of w. At
# |t| = 1/16, the first omitted derivative term 9|t|^8/11! < 5.3e-17.
const _THIN_DEPTH = 1/16
const _W_SERIES = (1/2,-1/6,1/24,-1/120,1/720,-1/5040,1/40320,-1/362880,1/3628800)

# Half the spacing *below* 1. At this magnitude the last Horner
# correction to 1/2 is smaller than half its lower spacing (the tail
# is < 1/4). Then q and the transmission round to 1, even for gain.
# Only skip operations whose Float64 results are known exactly. Keep
# the signed depth in every source and in the excess calculation.
const _UNIT_ROUNDING = eps(Float64)/4

@inline function _thin_weights(t)
    # w = (1-q)/t, q = (1-exp(-t))/t. Evaluate the small-depth
    # series once and recover both other weights without division.
    w = evalpoly(t,_W_SERIES)
    q = muladd(-t,w,1.0)
    return muladd(-t,q,1.0),q,w
end

@inline function _opaque_weights(t)
    q = 1.0/t
    0.0,q,(1-q)/t
end

# q = mean transmission, w = path-mean response to integrated emissivity.
# Both exist for zero extinction, including a finite spontaneous source.
@inline function _weights(t)
    t isa Float64 && abs(t) <= _UNIT_ROUNDING && return (1.0,1.0,0.5)
    if abs(t) < _THIN_DEPTH
        return _thin_weights(t)
    end
    if t isa Float64
        t >= 746.0 && return _opaque_weights(t)
        if abs(t) >= 1.0
            e = exp(-t)
            q = (1.0 - e) / t
            return e, q, (1.0 - q) / t
        end
        em1 = expm1(-t)
        q = -em1 / t
        return 1.0 + em1, q, (1.0 - q) / t
    end
    q = -expm1(-t)/t
    exp(-t),q,(1-q)/t
end

@inline function _segment(I, ds, α, S, χc, B)
    t = (α+χc)*ds
    e,q,w = _weights(t)
    source = (α*S + χc*B)*ds
    I*e + source*q, I*q + source*w, α*ds*w
end

# A ray represents a projected annulus [a,b]. Average its one-sided
# chord through the shell over d(p²). Its area times this mean path is
# exactly the intersected half-shell volume. Difference the two primitives
# algebraically to resolve thin shells and tiny central rays.
@inline _height(R,p) = sqrt((R-p)*(R+p))
function _chord(lo,hi,a,b)
    A,B = _height(hi,a),_height(hi,b)
    if lo <= a
        return (2/3)*(A+B-A*B/(A+B))
    end
    C,D = _height(lo,a),_height(lo,b)
    width = (hi-lo)*(hi+lo)
    da,db = width/(A+C),width/(B+D)
    (2/3)*(da+db-(B*D*da+A*C*db)/((A+B)*(C+D)))
end

struct _Ray
    first::Int
    area::Float64
    path::Vector{Float64}
    shift::Vector{Float64}
end

function _rays(r,u,order)
    rays = _Ray[]
    nz = length(r)-1
    # If r[1] > 0 the inner cavity is transparent on both legs.
    for ring in (r[1] == 0 ? 1 : 0):nz
        rlo = ring == 0 ? 0.0 : r[ring]
        rhi = r[ring+1]
        area = (rhi-rlo)*(rhi+rlo)
        a = rlo
        for i in 1:order
            b = i == order ? rhi : sqrt(rlo^2 + area*(i/order))
            a < b || error("Impact-parameter subdivision below floating-point resolution")
            p = sqrt((a^2+b^2)/2)
            first = max(1,ring)
            ds,shift = zeros(nz),zeros(nz)
            for k in first:nz
                lo,hi = r[k],r[k+1]
                ds[k] = _chord(lo,hi,a,b)
                if u !== nothing
                    # Chord average of μ u for linear radial velocity.
                    # μ dz = dr. Use the annulus midpoint in projected area.
                    x = max(lo,p)
                    ux = u[k]+(u[k+1]-u[k])*((x-lo)/(hi-lo))
                    shift[k] = (ux+u[k+1])/2 * ((_height(hi,p)+_height(x,p))/(hi+x))
                end
            end
            push!(rays,_Ray(first,π*(b-a)*(b+a),ds,shift))
            a = b
        end
    end
    rays
end

# Use a common observer velocity grid for every shell, even at rest.
# The omitted Gaussian tail beyond six thermal widths is < 3e-17.
# At two samples per narrowest width, the first Gaussian trapezoid
# alias is 2 exp(-4π²). Optically thick profiles still need refinement.
const _PROFILE_WIDTHS = 6

function _grid(T,u,samples)
    widths = sqrt.((K_BOLTZ/M_H) .* T)
    umax = u === nothing ? 0.0 : maximum(abs,u)
    span = umax + _PROFILE_WIDTHS*maximum(widths)
    n = ceil(Int,span/(minimum(widths)/samples))
    dv = span/n
    bins = (umax == 0 ? 0 : -n):n
    weights = [dv * ((umax == 0 && i > 0) ? 2 : 1) for i in bins]
    (;widths,v=collect(bins).*dv,weights)
end

include("H2Formal.jl")

# Normalize using the two nonnegative sums. This avoids a spurious ortho
# fraction above one if the population sum rounds slightly high.
function _ortho(p,model)
    o = sum(i -> p[i],model.ortho_idx)
    a = sum(i -> p[i],model.para_idx)
    o/(o+a)
end

@noinline function _ali_pop_chunk!(ws::H2ALIWorkspace, dp_max::Vector{Float64},
                                   T::AbstractVector{Float64}, nH::AbstractVector{Float64},
                                   nH2::AbstractVector{Float64}, nHe::AbstractVector{Float64},
                                   nHp::AbstractVector{Float64},
                                   tables::Union{Nothing,H2Tables}, model::H2Model,
                                   C_deexc_zones::Union{Nothing,Vector{Matrix{Float64}}},
                                   tid::Int, k1::Int, k2::Int)
    if k1 > k2
        dp_max[tid] = 0.0
        return nothing
    end
    Q = tables === nothing ? nothing : zeros(ws.nlev, ws.nlev)
    h2ws = tid == 1 ? ws.h2ws : H2Workspace(model)
    p_new = zeros(ws.nlev)
    mdp = 0.0
    for k in k1:k2
        C = if tables === nothing
            isnothing(C_deexc_zones) ? nothing : C_deexc_zones[k]
        else
            xo = _ortho(view(ws.pops,:,k),model)
            downward!(Q,tables,T[k],nH[k],nH2[k],nHe[k],nHp[k],xo)
        end
        opr = tables !== nothing && nH[k] == nHp[k] == 0 ? 3.0 : nothing
        _stationary!(p_new,h2ws,T[k],model,C,view(ws.J_eff,:,k),view(ws.β_eff,:,k),opr)
        if tables !== nothing
            mdp = max(mdp,abs(_ortho(p_new,model)-_ortho(view(ws.pops,:,k),model)))
        end
        for i in eachindex(p_new)
            mdp = max(mdp,abs(p_new[i]-ws.pops[i,k]))
            ws.pops[i,k] = p_new[i]
        end
    end
    dp_max[tid] = mdp
    return nothing
end

@noinline function _ali_energy_chunk!(ws::H2ALIWorkspace,
                                      T::AbstractVector{Float64}, nH::AbstractVector{Float64},
                                      nH2::AbstractVector{Float64}, nHe::AbstractVector{Float64},
                                      nHp::AbstractVector{Float64},
                                      tables::Union{Nothing,H2Tables}, model::H2Model,
                                      C_deexc_zones::Union{Nothing,Vector{Matrix{Float64}}},
                                      k1::Int, k2::Int)
    k1 <= k2 || return nothing
    Q = tables === nothing ? nothing : zeros(ws.nlev, ws.nlev)
    levels = model.levels
    trans = model.transitions
    for k in k1:k2
        p = view(ws.pops,:,k)
        ws.Λ_net[k] = nH2[k]*_net_power(p,trans,view(ws.β_eff,:,k),view(ws.J_eff,:,k))
        C = if tables === nothing
            isnothing(C_deexc_zones) ? nothing : C_deexc_zones[k]
        else
            xo = _ortho(p,model)
            downward!(Q,tables,T[k],nH[k],nH2[k],nHe[k],nHp[k],xo)
        end
        ws.Λ_coll[k] = nH2[k]*_collision_energy(p,levels,C,K_BOLTZ*T[k],true)
    end
    return nothing
end

"""
    solve_h2_ali!(ws, r, T, nH, nH2, nHe, nHp, ne, chi_c; u=nothing, ...)

Use either prescribed downward matrices (C_deexc_zones) or H2Tables
(tables). The latter updates the H₂ collider spin mixture together with
the radiation field, using v1's 3:1 ratio only when both reactive collider
densities vanish. No electron table is present in that data set.

Solve statistical equilibrium with continuum extinction chi_c [cm^-1].
The continuum emissivity is emission_chi times Bν(T). By default the
source is thermal (emission_chi = chi_c). Supply an independent
nonnegative emission_chi when extinction includes net gain. Alternatively
pass a SpectralContinuum containing both fields at each line frequency.
Uses observer velocity bins separated
by at most the minimum thermal width divided by `samples_per_width` and
`rays_per_shell` equal-area annuli per shell. The outer CMB is isotropic.

Check `converged` before use. A final formal sweep at exactly ws.pops
supplies ws.Jbar, ws.β_eff, ws.J_eff and the budget. Compare the volume
integral of ws.Λ_net - ws.Λ_cont [erg cm^-3 s^-1] to ws.luminosity[end]
[erg/s]. This transport check is distinct from population convergence.
"""
# Symmetrized 8-point Gauss-Hermite nodes `exp(-x_m^2)` and weights `2 w_m`
# (`sum(_GH4_W) === 1.0`) for `(1/√π) ∫_{-∞}^{∞} e^{-x^2} f(x^2) dx` in opaque stellar interiors.
const _GH4_EXP = (0.864759780085123, 0.26208214649406597, 0.019703411190335602, 0.00018620996273166783)
const _GH4_W   = (0.7460245153581547, 0.23447981532351803, 0.019270440241576533, 0.00022522907675073554)
const _OPAQUE_CORE_DEPTH = 2.0e3

function _find_opaque_core(r::AbstractVector{Float64}, T::AbstractVector{Float64},
                           nH2::AbstractVector{Float64}, chi_c::SpectralContinuum,
                           trans::Vector)
    nz = length(T)
    (nz >= 4 && r[1] == 0.0) || return 0
    nt = length(trans)
    max_B = 0.0
    @inbounds for i in 1:nt
        tr = trans[i]
        b = max(tr.Blu, tr.Bul)
        b > max_B && (max_B = b)
    end
    k_opaque = 0
    @inbounds for k in 1:(nz - 1)
        dr = r[k + 1] - r[k]
        χ_min = Inf
        ok = true
        for i in 1:nt
            χ_ik = chi_c.χ[i, k]
            if !(χ_ik * dr >= _OPAQUE_CORE_DEPTH && chi_c.jν[i, k] > 0.0)
                ok = false
                break
            end
            χ_ik < χ_min && (χ_min = χ_ik)
        end
        ok || break
        width_k = sqrt((K_BOLTZ / M_H) * T[k])
        α_bound = (H_PLANCK * C_LIGHT / (4π)) * nH2[k] * max_B / (sqrt(π) * width_k)
        (α_bound <= 1.0e-4 * χ_min) || break
        k_opaque = k
    end
    # Keep two full `c >= 2000` (`exp(-c) === 0.0`) shield shells inside the
    # ray-traced outer envelope so all exterior shells and emerging luminosity
    # are bit-isolated from the locally solved interior `1:k_core`.
    return k_opaque >= 3 ? (k_opaque - 2) : 0
end

@noinline function _opaque_core_moments_chunk!(ws::H2ALIWorkspace, T::AbstractVector{Float64},
                                               nH2::AbstractVector{Float64}, chi_c::SpectralContinuum,
                                               model::H2Model, k1::Int, k2::Int)
    k1 <= k2 || return nothing
    trans = model.transitions
    nt = ws.ntrans
    @inbounds for k in k1:k2
        inv_sqrtpi_w = 1.0 / (sqrt(π) * sqrt((K_BOLTZ / M_H) * T[k]))
        scale_k = (H_PLANCK * C_LIGHT / (4π)) * nH2[k]
        for i in 1:nt
            tr = trans[i]
            α = scale_k * (ws.pops[tr.l, k] * tr.Blu - ws.pops[tr.u, k] * tr.Bul)
            η = scale_k * ws.pops[tr.u, k] * tr.Aul
            χ_c = chi_c.χ[i, k]
            j_c = chi_c.jν[i, k]
            β_acc = L_acc = Je_acc = J_acc = 0.0
            for m in 1:4
                wm = _GH4_W[m]
                ϕm = _GH4_EXP[m] * inv_sqrtpi_w
                χ_tot = max(χ_c + α * ϕm, 0.5 * χ_c)
                inv_χ = 1.0 / χ_tot
                j_tot = (j_c + η * ϕm) * inv_χ
                J_acc += wm * j_tot
                if α > 0.0
                    β_acc  += wm * (χ_c * inv_χ)
                    L_acc  += wm * ((α * ϕm) * inv_χ)
                    Je_acc += wm * (j_c * inv_χ)
                else
                    β_acc  += wm
                    Je_acc += wm * j_tot
                end
            end
            ws.β_eff[i, k] = β_acc
            ws.Lstar[i, k] = L_acc
            ws.J_eff[i, k] = Je_acc
            ws.Jbar[i, k]  = J_acc
        end
    end
    return nothing
end

@noinline function _ng_accelerate!(pops::Matrix{Float64}, x0::Matrix{Float64},
                                   x1::Matrix{Float64}, x2::Matrix{Float64}, tol::Float64)
    nlev, nz = size(pops)
    A11 = A12 = A22 = b1 = b2 = d3_2 = 0.0
    @inbounds for k in 1:nz, i in 1:nlev
        p3 = pops[i, k]
        p2 = x2[i, k]
        p1 = x1[i, k]
        p0 = x0[i, k]
        d3 = p3 - p2
        u  = d3 - (p2 - p1)
        v  = d3 - (p1 - p0)
        d3_2 += d3 * d3
        A11  += u * u
        A12  += u * v
        A22  += v * v
        b1   += u * d3
        b2   += v * d3
    end
    (d3_2 > 0.0 && isfinite(d3_2) && isfinite(A11) && isfinite(A22)) || return false
    det = A11 * A22 - A12 * A12
    a = b = 0.0
    if det > 1.0e-20 * A11 * A22 && A11 > 0.0 && A22 > 0.0
        inv_det = 1.0 / det
        a = (A22 * b1 - A12 * b2) * inv_det
        b = (A11 * b2 - A12 * b1) * inv_det
    elseif A11 > 0.0
        a = b1 / A11
        b = 0.0
    else
        return false
    end
    (isfinite(a) && isfinite(b) && (abs(a) + abs(b) <= 8.0)) || return false
    res2 = d3_2 - 2.0 * (a * b1 + b * b2) + a * a * A11 + 2.0 * a * b * A12 + b * b * A22
    res2 < 0.85 * d3_2 || return false
    c3 = 1.0 - a - b
    neg_floor = -min(0.1 * tol, 1.0e-13)
    @inbounds for k in 1:nz
        s = 0.0
        for i in 1:nlev
            val = c3 * pops[i, k] + a * x2[i, k] + b * x1[i, k]
            (val >= neg_floor && isfinite(val)) || return false
            s += max(val, 0.0)
        end
        (0.999 <= s <= 1.001) || return false
    end
    @inbounds for k in 1:nz
        s = 0.0
        for i in 1:nlev
            val = max(c3 * pops[i, k] + a * x2[i, k] + b * x1[i, k], 0.0)
            pops[i, k] = val
            s += val
        end
        inv_s = 1.0 / s
        for i in 1:nlev
            pops[i, k] *= inv_s
        end
    end
    return true
end

function _solve_opaque_core!(ws::H2ALIWorkspace, k_core::Int,
                             T::AbstractVector{Float64}, nH::AbstractVector{Float64},
                             nH2::AbstractVector{Float64}, nHe::AbstractVector{Float64},
                             nHp::AbstractVector{Float64}, chi_c::SpectralContinuum,
                             tables::Union{Nothing,H2Tables}, model::H2Model,
                             C_deexc_zones::Union{Nothing,Vector{Matrix{Float64}}},
                             max_iter::Int, tol::Float64, warm_start::Bool)
    levels = model.levels
    nlev = ws.nlev
    if !warm_start || sum(view(ws.pops, :, 1:k_core)) <= 0.0
        @inbounds for k in 1:k_core
            kT = K_BOLTZ * T[k]
            Z = 0.0
            for i in 1:nlev
                ex = -levels[i].E_erg / kT
                v  = ex > -700.0 ? levels[i].g * exp(ex) : 0.0
                ws.pops[i, k] = v
                Z += v
            end
            for i in 1:nlev
                ws.pops[i, k] /= Z
            end
        end
    end
    nw_c = min(k_core, max(Threads.nthreads(), 1))
    dp_max = zeros(nw_c)
    nit = 0
    max_dp = Inf
    for iter in 1:max_iter
        nit = iter
        titan_pfor(nw_c) do tid
            k1 = ((tid - 1) * k_core) ÷ nw_c + 1
            k2 = (tid * k_core) ÷ nw_c
            _opaque_core_moments_chunk!(ws, T, nH2, chi_c, model, k1, k2)
            _ali_pop_chunk!(ws, dp_max, T, nH, nH2, nHe, nHp, tables, model, C_deexc_zones, tid, k1, k2)
        end
        max_dp = maximum(dp_max)
        max_dp < tol && break
    end
    titan_pfor(nw_c) do tid
        k1 = ((tid - 1) * k_core) ÷ nw_c + 1
        k2 = (tid * k_core) ÷ nw_c
        _opaque_core_moments_chunk!(ws, T, nH2, chi_c, model, k1, k2)
        _ali_energy_chunk!(ws, T, nH, nH2, nHe, nHp, tables, model, C_deexc_zones, k1, k2)
    end
    @inbounds for k in 1:k_core
        ws.Λ_cont[k] = ws.Λ_net[k]
        ws.luminosity[k] = 0.0
    end
    ws.luminosity[k_core + 1] = 0.0
    return (niters = nit, max_dp = max_dp, converged = max_dp < tol)
end

function solve_h2_ali!(ws::H2ALIWorkspace,
                       r::AbstractVector{Float64}, T::AbstractVector{Float64},
                       nH::AbstractVector{Float64}, nH2::AbstractVector{Float64},
                       nHe::AbstractVector{Float64}, nHp::AbstractVector{Float64},
                       ne::AbstractVector{Float64}, chi_c::Union{SpectralContinuum,AbstractVector{Float64}};
                       u::Union{Nothing,AbstractVector{Float64}} = nothing,
                       emission_chi::Union{Nothing,AbstractVector{Float64}} = nothing,
                       T_cmb::Float64 = 54.5, tables::Union{Nothing,H2Tables} = nothing,
                       model::H2Model = isnothing(tables) ? DEFAULT_H2_MODEL : tables.model,
                       C_deexc_zones::Union{Nothing,Vector{Matrix{Float64}}} = nothing,
                       max_iter::Int = 15, tol::Float64 = 1e-4, warm_start::Bool = false,
                       rays_per_shell::Int = 1, samples_per_width::Int = 2)
    nz     = ws.nz
    levels = model.levels
    trans  = model.transitions
    nlev   = ws.nlev
    ntrans = ws.ntrans

    # The sweeps use @inbounds. Reject mismatched tables and grids before
    # touching the previous solution, including a caller's warm start.
    nlev == length(levels) && ntrans == length(trans) ||
        throw(DimensionMismatch("ALI workspace and line model differ"))
    length(r) == nz+1 && (u === nothing || length(u) == nz+1) &&
        all(v -> length(v) == nz, (T,nH,nH2,nHe,nHp,ne)) ||
        throw(DimensionMismatch("ALI requires nz shells and nz+1 interfaces"))
    if tables !== nothing
        C_deexc_zones === nothing || throw(ArgumentError("Specify collision tables or fixed matrices"))
        model === tables.model || throw(ArgumentError("Use the level set belonging to the collision tables"))
    end
    if C_deexc_zones !== nothing
        length(C_deexc_zones) == nz && all(c -> size(c) == (nlev,nlev), C_deexc_zones) ||
            throw(DimensionMismatch("Expected one square collision matrix per zone"))
    end
    nz > 0 && max_iter > 0 && 0 < tol < Inf || throw(ArgumentError("Invalid ALI dimensions or convergence controls"))
    all(t -> 0 < t < Inf,T) && 0 <= T_cmb < Inf || throw(ArgumentError("Invalid ALI temperature"))
    all(isfinite,r) && r[1] >= 0 && all(k -> r[k] < r[k+1],1:nz) ||
        throw(ArgumentError("ALI radii must increase"))
    all(v -> all(x -> 0 <= x < Inf,v), (nH,nH2,nHe,nHp,ne)) ||
        throw(ArgumentError("Invalid ALI collider density"))
    # Signed net continuum extinction is meaningful only with an
    # independently specified nonnegative emission coefficient.
    if chi_c isa SpectralContinuum
        emission_chi === nothing || throw(ArgumentError("Spectral continuum already includes emission"))
        size(chi_c.χ) == size(chi_c.jν) == (ntrans,nz) ||
            throw(DimensionMismatch("Expected transition by shell continuum fields"))
        extinction,emission = chi_c.χ,chi_c.jν
    else
        extinction = chi_c
        emission = emission_chi === nothing ? chi_c : emission_chi
        length(emission) == length(extinction) == nz ||
            throw(DimensionMismatch("Expected one continuum value per shell"))
    end
    all(isfinite,extinction) && all(x -> 0 <= x < Inf,emission) ||
        throw(ArgumentError("Invalid ALI continuum extinction or emission"))
    u === nothing || all(isfinite,u) || throw(ArgumentError("Invalid ALI velocity"))

    rays_per_shell > 0 && samples_per_width > 0 || throw(ArgumentError("Invalid ALI quadrature"))
    ntrans > 0 || error("H₂ transfer requires a line table")
    all(t -> 1 <= t.u <= nlev && 1 <= t.l <= nlev && t.ν > 0,trans) ||
        throw(ArgumentError("Invalid H₂ transition"))

    if chi_c isa SpectralContinuum
        k_core = _find_opaque_core(r, T, nH2, chi_c, trans)
        if k_core > 0
            core_stats = _solve_opaque_core!(ws, k_core, T, nH, nH2, nHe, nHp, chi_c,
                                             tables, model, C_deexc_zones, max_iter, tol, warm_start)
            k_act = (k_core + 1):nz
            n_act = nz - k_core
            ws_act = H2ALIWorkspace(n_act, model)
            if warm_start
                copyto!(ws_act.pops, view(ws.pops, :, k_act))
            end
            chi_act = SpectralContinuum(chi_c.χ[:, k_act], chi_c.jν[:, k_act])
            C_act = C_deexc_zones === nothing ? nothing : C_deexc_zones[k_act]
            u_act = u === nothing ? nothing : view(u, (k_core + 1):(nz + 1))
            act_stats = solve_h2_ali!(ws_act, view(r, (k_core + 1):(nz + 1)),
                                      view(T, k_act), view(nH, k_act), view(nH2, k_act),
                                      view(nHe, k_act), view(nHp, k_act), view(ne, k_act), chi_act;
                                      u = u_act, T_cmb, tables, model, C_deexc_zones = C_act,
                                      max_iter, tol, warm_start, rays_per_shell, samples_per_width)
            copyto!(view(ws.pops, :, k_act), ws_act.pops)
            copyto!(view(ws.Jbar, :, k_act), ws_act.Jbar)
            copyto!(view(ws.Lstar, :, k_act), ws_act.Lstar)
            copyto!(view(ws.β_eff, :, k_act), ws_act.β_eff)
            copyto!(view(ws.J_eff, :, k_act), ws_act.J_eff)
            copyto!(view(ws.Λ_net, k_act), ws_act.Λ_net)
            copyto!(view(ws.Λ_coll, k_act), ws_act.Λ_coll)
            copyto!(view(ws.Λ_cont, k_act), ws_act.Λ_cont)
            copyto!(view(ws.luminosity, (k_core + 1):(nz + 1)), ws_act.luminosity)
            all(x -> all(isfinite,x),(ws.Λ_net,ws.Λ_cont,ws.luminosity,ws.Λ_coll)) ||
                error("Nonfinite H₂ energy accounting")
            return (niters = max(core_stats.niters, act_stats.niters),
                    max_dp = max(core_stats.max_dp, act_stats.max_dp),
                    converged = core_stats.converged && act_stats.converged,
                    bins = act_stats.bins, rays = act_stats.rays)
        end
    end
    volume = [zone_volume(r[k],r[k+1],true) for k in 1:nz]
    rays = _rays(r,u,rays_per_shell)
    grid = _grid(T,u,samples_per_width)
    nb = length(grid.v)
    scratch = (;I=zeros(nb,ntrans),D=zeros(nb,ntrans),Ic=zeros(ntrans),profile=zeros(nb))
    coeff = _coefficients(model,T,T_cmb,emission_chi;spectral=chi_c isa SpectralContinuum)

    # Initialize populations to Boltzmann LTE if not warm-starting
    if !warm_start || sum(ws.pops) <= 0.0
        @inbounds for k in 1:nz
            kT = K_BOLTZ * T[k]
            Z = 0.0
            for i in 1:nlev
                ex = -levels[i].E_erg / kT
                v  = ex > -700.0 ? levels[i].g * exp(ex) : 0.0
                ws.pops[i, k] = v
                Z += v
            end
            for i in 1:nlev
                ws.pops[i, k] /= Z
            end
        end
    end

    nw_k = min(nz, max(Threads.nthreads(), 1))
    dp_max = zeros(nw_k)
    nit = 0
    max_dp = Inf
    ng_stage = 0
    ng_x0 = max_iter >= 4 ? copy(ws.pops) : Matrix{Float64}(undef, 0, 0)
    ng_x1 = Matrix{Float64}(undef, 0, 0)
    ng_x2 = Matrix{Float64}(undef, 0, 0)
    for iter in 1:max_iter
        nit = iter
        _update_lines!(coeff,model,ws.pops,nH2)
        _formal!(ws,coeff,model,rays,grid,chi_c,volume,scratch,false)
        titan_pfor(nw_k) do tid
            k1 = ((tid - 1) * nz) ÷ nw_k + 1
            k2 = (tid * nz) ÷ nw_k
            _ali_pop_chunk!(ws,dp_max,T,nH,nH2,nHe,nHp,tables,model,C_deexc_zones,tid,k1,k2)
        end
        max_dp = maximum(dp_max)
        max_dp < tol && break
        if max_iter >= 4 && iter < max_iter
            ng_stage += 1
            if ng_stage == 1
                if isempty(ng_x1)
                    ng_x1 = similar(ws.pops)
                    ng_x2 = similar(ws.pops)
                end
                copyto!(ng_x1, ws.pops)
            elseif ng_stage == 2
                copyto!(ng_x2, ws.pops)
            elseif ng_stage == 3
                if _ng_accelerate!(ws.pops, ng_x0, ng_x1, ng_x2, tol)
                    copyto!(ng_x0, ws.pops)
                    ng_stage = 0
                else
                    copyto!(ng_x0, ng_x1)
                    copyto!(ng_x1, ng_x2)
                    copyto!(ng_x2, ws.pops)
                    ng_stage = 2
                end
            end
        end
    end
    _update_lines!(coeff,model,ws.pops,nH2)
    _formal!(ws,coeff,model,rays,grid,chi_c,volume,scratch,true)
    titan_pfor(nw_k) do tid
        k1 = ((tid - 1) * nz) ÷ nw_k + 1
        k2 = (tid * nz) ÷ nw_k
        _ali_energy_chunk!(ws,T,nH,nH2,nHe,nHp,tables,model,C_deexc_zones,k1,k2)
    end
    all(x -> all(isfinite,x),(ws.Λ_net,ws.Λ_cont,ws.luminosity,ws.Λ_coll)) ||
        error("Nonfinite H₂ energy accounting")
    return (niters=nit,max_dp=max_dp,converged=max_dp < tol,bins=nb,rays=length(rays))
end

function _net_power(p,trans,β,J)
    energy = zero(eltype(p))
    for (i,tr) in enumerate(trans)
        den = p[tr.l]*tr.Blu - p[tr.u]*tr.Bul
        energy += tr.ΔE*(p[tr.u]*tr.Aul*β[i] - den*J[i])
    end
    energy
end

include("H2Material.jl")

end # module H2Lines
