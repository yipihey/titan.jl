@inline _compl_st(c::T) where {T<:Real} = value(c) <= 0.0 ? (c - value(c)) : c

@inline function _stage_simplex_weight(pn::T, p0::Float64, αθ::Float64)::T where {T<:Real}
    p0 <= 0.0 && return pn / αθ
    return (pn * (αθ * p0 + pn)) / (p0 + αθ * pn)
end

"""
Positivity-preserving, `O(Δt²)` second-order stage-`θ` blend on a 3-vertex chemical simplex
`(1 - a - b, a, b)`. Matches Trapezoidal / `θ`-averaging `θ p_n + (1 - θ) p_0 + O((p_n - p_0)²)`
for smooth variations (`_blend_simplex_pair_θ(a_0, b_0, a_0, b_0, 0.5) === (a_0, b_0)` bit-exact in
IEEE-754 since `1 + α_{1/2} = 4`), reduces to `(a_n, b_n)` identically at `θ = 1`, and scales
linearly with `p_n` in both asymptotic limits `p_n ≪ p_0` and `p_n ≫ p_0` — eliminating the
Crank–Nicolson positivity non-existence floor `p_θ ≥ (1 - θ) p_0` when an ionization or
dissociation front bleaches a species by more than `(1 - θ)⁻¹` within a single `γ Δt` stage.
"""
@inline function _blend_simplex_pair_θ(a_n::T, b_n::T, a_0::Float64, b_0::Float64, θ::Float64) where {T<:Real}
    (θ == 1.0 || !(0.0 < θ < 1.0)) && return (a_n, b_n)
    αθ  = 2.0 / θ - 1.0
    c_n = _compl_st(one(T) - a_n - b_n)
    c_0 = max(1.0 - a_0 - b_0, 0.0)
    w0  = _stage_simplex_weight(c_n, c_0, αθ)
    wa  = _stage_simplex_weight(a_n, a_0, αθ)
    wb  = _stage_simplex_weight(b_n, b_0, αθ)
    tot = (c_0 + a_0 + b_0) + ((w0 - c_0) + (wa - a_0) + (wb - b_0))
    value(tot) > 0.0 || return (θ * a_n + (1.0 - θ) * a_0, θ * b_n + (1.0 - θ) * b_0)
    inv_tot = one(T) / tot
    return (wa * inv_tot, wb * inv_tot)
end

@inline function _invert_stage_simplex_weight(w_req::Float64, p0::Float64, θ::Float64, cfg::TitanConfig)::Float64
    cfg.radiation.closure !== :m1 && return (w_req - (1.0 - θ) * p0) / θ
    w_req <= 0.0 && return 0.0
    (θ == 1.0 || !(0.0 < θ < 1.0)) && return w_req
    αθ = 2.0 / θ - 1.0
    p0 <= 0.0 && return αθ * w_req
    b = αθ * (p0 - w_req)
    disc = sqrt(b * b + 4.0 * w_req * p0)
    return b >= 0.0 ? (2.0 * w_req * p0) / (disc + b) : 0.5 * (disc - b)
end

"""
Positivity-preserving, `O(Δt²)` second-order stage-`θ` blend for a positive scalar unknown
(`E_g` under `:m1`). Matches `θ p_n + (1 - θ) p_0 + O((p_n - p_0)²)` (`_blend_pos_θ(p_0, p_0, 0.5) === p_0`
bit-exact in IEEE-754), reduces to `p_n` at `θ = 1`, and scales linearly as `(2/θ - 1) p_n` when
`p_n ≪ p_0`, eliminating the Crank–Nicolson `E_θ ≥ (1 - θ) E_0` positivity non-existence barrier
and `-E_0 / E_n` Wien-tail step blowup when an ionization front or photosphere cools/recombines.
"""
@inline function _blend_pos_θ(pn::T, p0::Float64, θ::Float64)::T where {T<:Real}
    (θ == 1.0 || !(0.0 < θ < 1.0)) && return pn
    αθ = 2.0 / θ - 1.0
    p0 <= 0.0 && return pn / αθ
    s = max(abs(value(pn)), p0)
    s <= 0.0 && return pn / αθ
    xn = pn / s
    x0 = p0 / s
    return s * ((xn * (αθ * x0 + xn)) / (x0 + αθ * xn))
end

# Exact Bernoulli exponential-attenuation factor `Φ(τ) = τ exp(-τ) / (1 - exp(-τ)) ∈ [0, 1]`
# coupling cell-mean energy density `E_k` to exiting face luminosity `A_{k+1} F_{k+1}` so the
# conservative energy row satisfies `A_{k+1} F_{k+1} = exp(-τ) (A_k F_k + L_{em,k})` and
# absorbed power `(1 - exp(-τ)) (A_k F_k + L_{em,k})` identically for all `τ ∈ [0, ∞)`.
@inline function _bernoulli_atten(tau)
    tv = value(tau)
    tv <= 0.0 && return one(tau)
    if tv < 1.0e-4
        return one(tau) - tau * (0.5 - tau * ((1.0 / 12.0) - (1.0 / 720.0) * (tau * tau)))
    end
    tv >= 250.0 && return zero(tau)
    return (tau * exp(-tau)) / (-expm1(-tau))
end

@inline function _cone_h_from_rsrc2(rsrc2::T, rj::T)::T where {T<:Real}
    rj2    = rj * rj
    ratio2 = value(rj2) > 0.0 ? (rsrc2 / rj2) : one(T)
    arg_mu = one(T) - 0.999999 * min(ratio2, one(T))
    mu_s   = value(arg_mu) > 1.0e-12 ? sqrt(arg_mu) : T(1.0e-6)
    return 0.5 * (one(T) + mu_s)
end

# In LTE, rounding cκE and then subtracting the emissivity can leave
# a spurious heat source of order one gas tolerance per shell. Recover
# the low part of the stage average for the explicit product only.
# Other material coefficients still use the represented stage state.
@inline function _exchange_value(κ, mean, η, current, prior, θ, tail=0.0)
    low = 0.0
    if θ != 1.0
        a, b = θ*current, (1.0-θ)*prior
        d = mean - a
        low = (a - (mean - d)) + (b - d)  # TwoSum
        if θ != 0.5  # halving the normal input energies is exact
            low += fma(θ,current,-a) + fma(1.0-θ,prior,-b)
        end
    end
    p = C_LIGHT*κ
    fma(p,mean,-η) + fma(fma(C_LIGHT,κ,-p),mean,p*(low+tail))
end

@inline function _continuum_exchange(κ, mean, η, current, prior, θ, tail=0.0)
    y = _exchange_value(value(κ),value(mean),value(η),value(current),prior,θ,tail)
    mean isa Float64 && return y
    # As for gas storage, preserve the derivatives of the physical
    # expression. Differentiating the rounding error is inappropriate.
    x = C_LIGHT*κ*mean - η
    (x - value(x)) + y
end

# Add the stored endpoint remainders to the error of the high-word
# stage average. Compute the identical absorption in both equations.
@inline function _group_exchange(w,old,g,k,θ,compensated,m1_pos=false)
    m1_pos && return C_LIGHT * w.kap_E[g,k] * w.Eθ[g,k] - w.emiss[g,k]
    tail = compensated ? θ*w.E_lo[g,k] + (1-θ)*old.ir.energy_lo[g,k] : 0.0
    _continuum_exchange(w.kap_E[g,k],w.Eθ[g,k],w.emiss[g,k],w.En[g,k],old.E[g,k],θ,tail)
end

# Apply after every chemistry cache lookup so a sub-spacing update of
# the radiation energy cannot reuse stale line power. At fixed populations
# this is exact for single photons. The quadratic reverse rate omits only
# the square of the fractional energy remainder for positive energy.
@inline function _atomic_remainder(E,lo,prior,prior_lo,mean,θ)
    W = Base.TwicePrecision{Float64}
    current = W(E,lo)
    stage = θ==1 ? current : θ*current+(1-θ)*W(prior,prior_lo)
    Float64(stage-mean)
end

function _correct_atomic_lines!(w,old,θ)
    # Use the same groups as the compensated atomic products.
    for k in axes(w.En,2), g in COMPENSATED_LINE_GROUPS
        tail = _atomic_remainder(value(w.En[g,k]),w.E_lo[g,k],old.E[g,k],
                                 old.ir.energy_lo[g,k],value(w.Eθ[g,k]),θ)
        w.Λ_line[g,k] += w.cr_trips[k].line_slope[g]*tail
    end
    nothing
end

# Radiation force work in the energy row, shared with the formal solver.
@inline function _force_work(wk,k,nz,dm,u,χ,F,g,bc)
    if k > 1
        wk += 0.5 * dm[k] * u[k] * χ[g,k] * F[g,k] / C_LIGHT
    end
    if k < nz || bc.outer_kind in (:free, :constant_p)
        wk += 0.5 * dm[k] * u[k+1] * χ[g,k+1] * F[g,k+1] / C_LIGHT
    end
    wk
end

# The moment equation evolves lab-frame energy. The new formal sweep
# must return lab-frame face power, including transport of the background.
# All other terms in the zeroth moment already have volume sources.
function _ir_coefficients!(χ,emit,w,bc,bath,molecular)
    n = length(χ)
    for k in 1:n
        ρ,E = w.dθ[k],w.Eθ[1,k]
        σ = w.sig_s_m[1,k]
        α = molecular ? w.mol_ir[k][2] : zero(E)
        χ[k] = ρ*(w.kap_E[1,k]+σ)+α
        # Use the exact same signed group loss. The αE term puts back
        # absorption before attenuating rays. Scattering cancels in LTE.
        work = _force_work(zero(E),k,n,w.dmθ,w.uθ,w.chi_mom,w.Fθ,1,bc)
        emit[k] = ρ*(w.emiss[1,k]/C_LIGHT-w.kap_E[1,k]*bath) +
            (w.Λ_line[1,k]-work/w.dVθ[k])/C_LIGHT + (ρ*σ+α)*(E-bath)
    end
end

# Freeze only for the band preconditioner. Newton products differentiate
# the full formal sweep through every shell, without changing old history.
function _ir_sweep!(w,stage,bc,bath,dt,θ,molecular,freeze,sink,edge,cfg)
    n = length(w.dθ)
    grid = stage.grid.disk
    old = TimeRays.field(grid,stage.old)
    if stage.snapshot
        TimeRays.moments!(old,grid)
        TimeRays.factors!(view(w.f_edd,1,:),stage.grid,old,bath)
        return nothing
    end
    χ,emit = similar(w.dθ),similar(w.dθ)
    _ir_coefficients!(χ,emit,w,bc,bath,molecular)
    return freeze ? _ir_advance!(w,stage,old,bath,dt,θ,value.(χ),value.(emit),nothing,edge,cfg) :
                     _ir_advance!(w,stage,old,bath,dt,θ,χ,emit,sink,edge,cfg)
end

function _ir_advance!(w,stage,old,bath,dt,θ,χ::Vector{S},emit,sink,edge,cfg) where S
    trial = similar(stage.old,S)
    grid = stage.grid.disk
    out = TimeRays.field(grid,trial)
    exits = cfg.radiation.matched_ir ? similar(out.outward) : nothing
    h = C_LIGHT*θ*dt
    profile_bath = cfg.radiation.reconstruct_ir ? bath : nothing
    TimeRays.advance!(out,old,grid,χ,emit,h,0.;exits,profile_bath)
    TimeRays.factors!(view(w.f_edd,1,:),stage.grid,out,bath)
    if exits !== nothing
        match = _match_ir!(w,stage.grid,out,exits,bath,h,χ,edge,cfg)
        sink === nothing || (sink[:ir_match] = match)
    end
    if sink !== nothing
        sink[:ir_trial] = trial
        sink[:ir_bath] = bath
        sink[:ir_sweep] = out
        sink[:ir_chi] = χ
    end
    out.power_c
end

# Only the history and diagnostic output need explicit half-chord
# means. Their common multiplicative factor cancels in K/J above.
function _ir_history!(sink,stage,w,edge,adv,work,h)
    out = sink[:ir_sweep]
    lab = similar(out.power_c)
    for j in eachindex(lab)
        lab[j] = (w.Aθ[j]*(w.Fθ[1,j]+w.uθ[j]*edge)+adv[j]+work[j])/C_LIGHT
    end
    sink[:ir_power_c] = copy(out.power_c)
    sink[:ir_excess] = copy(out.energy)
    match = get(sink,:ir_match,nothing)
    if match !== nothing && !match.valid
        # Use the existing stage rollback, never clip a negative ray gain.
        sink[:ir_shift] = nothing
        return
    end
    sink[:ir_shift] = TimeRays.split_streaming!(out,stage.grid.disk,sink[:ir_chi],h,lab,
        sink[:ir_bath],match === nothing ? nothing : match.increments)
end

# Only the angular closure needs the extra coefficients. Do not modify
# continuum opacities (also used by force, convection and H₂ transport)
# or emissivity (the energy rows already contain the net line rate).
@inline function _angular_coefficients(ρ, T, E, χ, κ, η, σ, mol)
    depth = ρ * χ
    if mol !== nothing
        # A molecular term must not hide a rejected continuum trial.
        _vef_extinction(κ, σ, ρ, T)
        j, α = mol
        depth += α
        η += j / ρ
        κ += α / ρ
    end
    return depth, vef_source(η, κ, σ, E, ρ, T)
end

# The formal sweep returns H / J_total. Use the total energy of the
# upwind cell. Subtracting the isotropic bath again reverses an inward
# flux when the material is cooler than the bath. At H=0 a static
# interface transports no energy even if its cell energies differ.
@inline _thin_flux_over_c(h, left, right) = h * (value(h) >= 0 ? left : right)

# Energy is already reconstructed at the face. Interpolate the angular
# factor there. Applying the sphericality factor a second time to a
# streaming field would shift an inverse-square profile by half a cell.
# Linear interpolation keeps f between the two moment ratios.
@inline function _thin_work_pressure(fl, fr, rl, r, rr, energy)
    energy * (fl + (fr-fl) * ((r-rl)/(rr-rl)))
end

# The centred work pairs with the pressure gradient in the diffusion
# equation. Transition to the face value with the flux constraint.
@inline function _work_pressure(left, right, ml, mr, thin, tie)
    centred = (mr*left + ml*right)/(ml+mr)
    (1-tie)*centred + tie*thin
end

# The usual van Leer reconstruction is bounded on a uniform grid.
# On a wider donor cell the distance to the face can exceed half the
# centre spacing. Restrict the extrapolation to the interval between
# neighbouring cell averages, so a positive donor cannot export
# negative energy. This adds no energy floor.
@inline function _radiation_face_energy(E, r, rc, speed, j, nz)
    face = vanleer_face(E, r, rc, speed, j, nz)
    lo, hi = minmax(E[j-1], E[j])
    value(face) < value(lo) ? lo : value(face) > value(hi) ? hi : face
end

# g is the mean direction cosine of the *outgoing* hemisphere.
# Incoming isotropic radiation carries energy E_bg/2 and flux -c E_bg/4.
# Write g*(E - E_bg/2) - E_bg/4 as deviations from an isotropic bath
# so that exact equilibrium gives zero and small E-E_bg is retained.
@inline _outer_flux_over_c(g, E, E_bg) = g*(E-E_bg) + (g-0.5)*(0.5*E_bg)

# A half-shell lump at each end carries excess specific kinetic energy
# (u_right-u_left)^2/8 relative to motion at the mean speed. Advect this
# excess from the donor shell. Both the limiter and gas energy equation
# must use precisely the same divergence, including the boundary convention.
@inline function _kinetic_flux(dmdt,u,j)
    @inbounds begin
        flux = dmdt[j]
        donor = value(flux) >= 0.0 ? j-1 : j
        return flux * 0.125 * (u[donor+1]-u[donor])^2
    end
end

@inline function _kinetic_divergence(dmdt,u,k,nz)
    lo = k > 1  ? _kinetic_flux(dmdt,u,k)   : zero(eltype(u))
    hi = k < nz ? _kinetic_flux(dmdt,u,k+1) : zero(eltype(u))
    return hi-lo
end

@inline function _momentum_fraction(sL,sR,phi_max)
    phi0 = if value(sL) * value(sR) > 0.0
        q = abs(value(sL)) <= abs(value(sR)) ? (sL / sR) : (sR / sL)
        q2 = q*q
        opq2 = 1.0 + q2
        (2.0*q2)/(opq2*opq2)
    else
        zero(sL)
    end
    return 0.5 * (phi0 + phi_max - sqrt((phi0 - phi_max)^2 + 1.0e-16))
end

@inline _resid_nchunks(::Type{T}, nz::Int) where {T} =
    (Threads.nthreads() > 1 && (T <: ForwardDiff.Dual ? nz >= 64 : nz >= 128)) ?
    min(Threads.nthreads(), cld(nz, 32)) : 1

@noinline function _resid_unpack_geom_range!(rws::_ResidWS{T}, δ::AbstractVector{T},
                                   st::SimState, old::OldStageData, sc::NewtonScales,
                                   cfg::TitanConfig, L::EqLayout,
                                   dt::Float64, θ::Float64,
                                   nz::Int, ng::Int, ns::Int, ny::Int, neqn::Int,
                                   sph::Bool, lrad::Bool, lchem::Bool, inc_D::Bool,
                                   lnuc::Bool, has_nuc::Bool, ltdc::Bool,
                                   j1::Int, j2::Int) where {T<:Real}
    rn = rws.rn; mn = rws.mn; un = rws.un; wn = rws.wn
    dn = rws.dn; Tn = rws.Tn
    En = rws.En; Fn = rws.Fn; xn = rws.xn; Yn = rws.Yn
    rθ = rws.rθ; uθ = rws.uθ; mθ = rws.mθ; wθ = rws.wθ
    Aθ = rws.Aθ; ug = rws.ug; ur = rws.ur
    dVn = rws.dVn; dVθ = rws.dVθ; dmn = rws.dmn; dmθ = rws.dmθ
    rcθ = rws.rcθ; Azθ = rws.Azθ; dθ = rws.dθ; Tθ = rws.Tθ
    Eθ  = rws.Eθ;  xθ  = rws.xθ;  Yθ = rws.Yθ; Ptθ = rws.Ptθ
    use_pos_Eθ = cfg.radiation.closure === :m1
    has_rho_lo = !isempty(st.rho_lo)
    n_elo      = size(st.E_lo, 1)

    @inbounds for j in j1:j2
        off = (j - 1) * neqn
        rn_j = st.r[j] + sc.s_r[j] * δ[off + L.ir]
        mn_j = st.m[j] + sc.s_m[j] * δ[off + L.im]
        un_j = st.u[j] + sc.s_u[j] * δ[off + L.iu]
        wn_j = ltdc ? (st.w[j] + sc.s_w[j] * δ[off + L.iw]) : zero(T)
        rn[j] = rn_j; mn[j] = mn_j; un[j] = un_j; wn[j] = wn_j
        for g in 1:ng
            Fn[g, j] = st.F[g, j] + sc.s_F[g, j] * δ[off + idx_F(L, g)]
        end
        rθ_j = θ * rn_j + (1.0 - θ) * old.r[j]
        uθ_j = θ * un_j + (1.0 - θ) * old.u[j]
        rθ[j] = rθ_j
        uθ[j] = uθ_j
        mθ[j] = θ * mn_j + (1.0 - θ) * old.m[j]
        wθ[j] = ltdc ? (θ * wn_j + (1.0 - θ) * old.w[j]) : zero(T)
        Aθ[j] = face_area(rθ_j, sph)
        ug_j  = (rn_j - old.r[j]) / dt
        ug[j] = ug_j
        ur[j] = uθ_j - ug_j

        if j <= nz
            if !has_rho_lo
                dn[j] = _density_update(st.rho[j], δ[off + L.id])
                rws.rho_lo[j] = 0.0
            else
                dn[j], rws.rho_lo[j] = _density_update(st.rho[j], st.rho_lo[j], δ[off + L.id])
            end
            Tn[j] = st.T[j] * exp(δ[off + L.it])
            for g in 1:ng
                d_eg = δ[off + idx_E(L, g)]
                if g <= n_elo
                    En[g, j], rws.E_lo[g, j] = _ir_update(st.E[g, j], st.E_lo[g, j], d_eg)
                else
                    En[g, j] = st.E[g, j] * posmap(d_eg)
                end
            end
            if lchem
                sp = unpack_species_softmax(view(st.x_chem, :, j),
                                            view(δ, (off + L.ix0 + 1):(off + L.ix0 + ns)), inc_D)
                xn[I_HP, j]   = sp.xHp
                xn[I_H2, j]   = sp.xH2
                xn[I_HEP, j]  = sp.xHep
                xn[I_HEPP, j] = sp.xHepp
                if inc_D
                    xn[I_DP, j] = sp.xDp
                    xn[I_HD, j] = sp.xHD
                end
            end
            if lnuc
                for i in 1:ny
                    y0 = st.Y_nuc[i, j] > 0.0 ? st.Y_nuc[i, j] : 1.0e-30
                    Yn[i, j] = y0 * posmap(δ[off + idx_Y(L, i)])
                end
            elseif has_nuc
                for i in 1:NNUC_NS
                    Yn[i, j] = T(st.Y_nuc[i, j])
                end
            end
        end
    end

    k_end = min(j2, nz)
    @inbounds for k in j1:k_end
        rn_hi = k < j2 ? rn[k + 1] : (st.r[k + 1] + sc.s_r[k + 1] * δ[k * neqn + L.ir])
        rθ_hi = k < j2 ? rθ[k + 1] : (θ * rn_hi + (1.0 - θ) * old.r[k + 1])
        dVn_k = zone_volume(rn[k], rn_hi, sph)
        dVθ_k = zone_volume(rθ[k], rθ_hi, sph)
        dmn_k = dn[k] * dVn_k
        dVn[k] = dVn_k
        dVθ[k] = dVθ_k
        dmn[k] = dmn_k
        dmθ[k] = θ * dmn_k + (1.0 - θ) * old.dm[k]
        rcθ_k  = 0.5 * (rθ[k] + rθ_hi)
        rcθ[k] = rcθ_k
        Azθ[k] = face_area(rcθ_k, sph)
        dθ[k]  = θ * dn[k] + (1.0 - θ) * old.rho[k]
        Tθ[k]  = θ * Tn[k] + (1.0 - θ) * old.T[k]
        Ptθ[k] = zero(T)
        if lrad
            for g in 1:ng
                Eθ[g, k] = use_pos_Eθ ? _blend_pos_θ(En[g, k], old.E[g, k], θ) :
                                        (θ * En[g, k] + (1.0 - θ) * old.E[g, k])
            end
        end
        if lchem
            if cfg.radiation.closure !== :m1 || θ == 1.0 || ns < 2
                for s in 1:ns
                    xθ[s, k] = θ * xn[s, k] + (1.0 - θ) * old.x_chem[s, k]
                end
            else
                xθ[I_HP, k], xθ[I_H2, k] = _blend_simplex_pair_θ(
                    xn[I_HP, k], xn[I_H2, k], old.x_chem[I_HP, k], old.x_chem[I_H2, k], θ)
                if ns >= 4
                    xθ[I_HEP, k], xθ[I_HEPP, k] = _blend_simplex_pair_θ(
                        xn[I_HEP, k], xn[I_HEPP, k], old.x_chem[I_HEP, k], old.x_chem[I_HEPP, k], θ)
                end
                if inc_D
                    xθ[I_DP, k], xθ[I_HD, k] = _blend_simplex_pair_θ(
                        xn[I_DP, k], xn[I_HD, k], old.x_chem[I_DP, k], old.x_chem[I_HD, k], θ)
                elseif ns >= 6
                    for s in 5:ns
                        xθ[s, k] = θ * xn[s, k] + (1.0 - θ) * old.x_chem[s, k]
                    end
                end
                if ns == 3 || ns == 5 || ns > 6
                    for s in (ns == 3 ? (3:3) : (ns == 5 ? (5:5) : (7:ns)))
                        xθ[s, k] = θ * xn[s, k] + (1.0 - θ) * old.x_chem[s, k]
                    end
                end
            end
        end
        if lnuc
            for i in 1:ny
                Yθ[i, k] = θ * Yn[i, k] + (1.0 - θ) * old.Y_nuc[i, k]
            end
        elseif has_nuc
            for i in 1:NNUC_NS
                Yθ[i, k] = T(st.Y_nuc[i, k])
            end
        end
    end
    return nothing
end

function _resid_unpack_geom_pfor!(rws::_ResidWS{T}, δ::AbstractVector{T},
                                  st::SimState, old::OldStageData, sc::NewtonScales,
                                  cfg::TitanConfig, L::EqLayout,
                                  dt::Float64, θ::Float64,
                                  nz::Int, ng::Int, ns::Int, ny::Int, neqn::Int,
                                  sph::Bool, lrad::Bool, lchem::Bool, inc_D::Bool,
                                  lnuc::Bool, has_nuc::Bool, ltdc::Bool,
                                  nw::Int) where {T<:Real}
    nb = nz + 1
    titan_pfor(nw) do w
        j1 = ((w - 1) * nb) ÷ nw + 1
        j2 = (w * nb) ÷ nw
        j1 <= j2 && _resid_unpack_geom_range!(rws, δ, st, old, sc, cfg, L, dt, θ,
                                              nz, ng, ns, ny, neqn, sph, lrad, lchem, inc_D,
                                              lnuc, has_nuc, ltdc, j1, j2)
    end
    return nothing
end

@inline function _store_cr_trip!(rws::_ResidWS{T}, k::Int, ng::Int, cr_val) where {T<:Real}
    if ng <= CR_SUMMARY_MAXG
        if cr_val === nothing
            rws.cr_trips[k] = nothing
        elseif cr_val isa CRTripletSummary{T} && T !== Float64
            zb = rws.cr_bufs[k]
            copyto!(zb, cr_val.buf)
            rws.cr_trips[k] = CRTripletSummary{T}(cr_val.ng, zb, cr_val.line_slope)
        else
            rws.cr_trips[k] = cr_val::Union{CRTripletSummary{T},CRTripletSummary{Float64}}
        end
    else
        rws.cr_trips_full[k] = cr_val === nothing ? nothing :
            (cr_val::Union{CRTripletResult{T},CRTripletResult{Float64}})
    end
    return nothing
end

function _resid_eos_zone_pfor!(rws::_ResidWS{T}, old::OldStageData, cfg::TitanConfig,
                               lte_tab::Union{Nothing,LTETable}, tdc_par::TDCPar,
                               θ::Float64, nz::Int, ng::Int, ns::Int,
                               lrad::Bool, ltdc::Bool, reuse_cr::Bool,
                               merge_f64::Bool, dual_skip::Bool, nmemo::Bool,
                               lcache::Union{Nothing,LRespCache},
                               nuc_pre_in::Union{Nothing,Tuple{Vector{EosLteNucPrecomp},Vector{EosLteNucPrecomp}}},
                               N_col_H_θ_vec::Vector{T}, N_col_He1_θ_vec::Vector{T}, N_col_He2_θ_vec::Vector{T}) where {T<:Real}
    rn = rws.rn; wn = rws.wn; dn = rws.dn; Tn = rws.Tn
    En = rws.En; xn = rws.xn; Yn = rws.Yn
    rθ = rws.rθ; dθ = rws.dθ; Tθ = rws.Tθ
    Eθ = rws.Eθ; xθ = rws.xθ; Yθ = rws.Yθ
    pn = rws.pn; en = rws.en; pθ = rws.pθ; eθ = rws.eθ
    csθ = rws.csθ; Ptθ = rws.Ptθ; N_H2_col = rws.N_H2_col

    titan_pfor(nz) do k
        Ynk = view(Yn, :, k)
        Yθk = view(Yθ, :, k)
        xnk = view(xn, :, k)
        xθk = view(xθ, :, k)
        Enk = view(En, :, k)
        Eθk = view(Eθ, :, k)
        pre_nk = nuc_pre_in !== nothing ? nuc_pre_in[1][k] : nothing
        pre_θk = nuc_pre_in !== nothing ? nuc_pre_in[2][k] : nothing
        p_m = zero(T); u_m = zero(T); cs_m = zero(T); cs_c = zero(T); cs_n = zero(T)
        cr_m::_AnyCRTripF64 = nothing
        cr_c::_AnyCRTripF64 = nothing
        cr_k::Union{Nothing,CRTripletSummary{T},CRTripletSummary{Float64},CRTripletResult{T},CRTripletResult{Float64}} = nothing
        if merge_f64
            f_loc, ins_k, ex_k = _lresp_setup(dθ[k], Tθ[k], xθk, Eθk, N_H2_col[k],
                                              rws.N_out_H_θ[k], rws.N_out_He1_θ[k], rws.N_out_He2_θ[k],
                                              rθ[k + 1] - rθ[k], cfg, ng, ns, lrad, Yθk)
            v_k = _get_key_buf()
            _key_push!(v_k, ins_k)
            y_k, _, cr_m_raw = lresp_base!(lcache.entries[k], f_loc, v_k, 2 + ns, ex_k, cfg)
            cr_m = cr_m_raw::_AnyCRTripF64
            p_m = convert(T, y_k[1]); u_m = convert(T, y_k[2])
            cs_m = convert(T, sqrt(max((5.0 / 3.0) * p_m / dθ[k], zero(p_m / dθ[k]))))
        end
        skip_dual = false
        ent_θ = nothing
        if dual_skip
            dr_θk = rθ[k + 1] - rθ[k]
            if _no_partials(dθ[k]) && _no_partials(Tθ[k]) && _const_in(xθk) && (!lrad || _const_in(Eθk)) &&
               _no_partials(N_H2_col[k]) && _no_partials(rws.N_out_H_θ[k]) && _no_partials(rws.N_out_He1_θ[k]) &&
               _no_partials(rws.N_out_He2_θ[k]) && _no_partials(dr_θk) && _const_in(Yθk)
                inc_D_lr = cfg.microphysics.include_deuterium && ns >= 6
                fm_lr = _lresp_flip_mask(xθk, ns, inc_D_lr)
                v_k = _get_key_buf()
                _key_push!(v_k, dθ[k]); _key_push!(v_k, Tθ[k]); _key_push!(v_k, xθk)
                _lr_flip!(v_k, fm_lr)
                ng_eff_lr = max(ng, 1)
                if lrad
                    _key_push!(v_k, Eθk)
                else
                    for _ in 1:ng_eff_lr; push!(v_k, 0.0); end
                end
                _key_push!(v_k, N_H2_col[k]); _key_push!(v_k, rws.N_out_H_θ[k])
                _key_push!(v_k, rws.N_out_He1_θ[k]); _key_push!(v_k, rws.N_out_He2_θ[k]); _key_push!(v_k, dr_θk)
                ex_k = if isempty(Yθk) && fm_lr == 0
                    _EMPTY_F64_VEC
                else
                    eb = _get_exkey_buf()
                    !isempty(Yθk) && _key_push!(eb, Yθk)
                    fm_lr != 0 && push!(eb, -Float64(fm_lr))
                    eb
                end
                ent_θ = lresp_lookup(lcache.entries[k], v_k, ex_k, cfg)
            end
        end
        if ent_θ !== nothing
            p_c = ent_θ.y[1]; u_c = ent_θ.y[2]
            cs_c = convert(T, sqrt(max((5.0 / 3.0) * p_c / pval(dθ[k]), zero(p_c))))
            cr_c = ent_θ.aux::_AnyCRTripF64
            if θ == 1.0
                pn[k] = convert(T, p_c); en[k] = convert(T, u_c)
                cs_n = cs_c; cr_k = cr_c
                skip_dual = true
            end
        end
        if !skip_dual && merge_f64 && θ == 1.0
            pn[k] = p_m; en[k] = u_m; cs_n = cs_m; cr_k = cr_m
        elseif !skip_dual
            nkey = nothing; pe_n = nothing
            if nmemo
                nkey = _get_key_buf()
                _key_push!(nkey, dn[k]); _key_push!(nkey, Tn[k]); _key_push!(nkey, xnk); _key_push!(nkey, Enk)
                _key_push!(nkey, rws.N_col_H_n[k]); _key_push!(nkey, rws.N_col_He1_n[k]); _key_push!(nkey, rws.N_col_He2_n[k])
                _key_push!(nkey, rn[k + 1] - rn[k]); _key_push!(nkey, Ynk)
                if dual_skip && _const_in(dn[k]) && _const_in(Tn[k]) && _const_in(xnk) && _const_in(Enk) &&
                   _const_in(rws.N_col_H_n[k]) && _const_in(rws.N_col_He1_n[k]) && _const_in(rws.N_col_He2_n[k]) &&
                   _const_in(rn[k + 1] - rn[k]) && _const_in(Ynk)
                    pe_n = lresp_nlookup(lcache.entries[k], nkey, cfg)
                end
            end
            if pe_n !== nothing
                pn[k] = convert(T, pe_n[1]); en[k] = convert(T, pe_n[2])
            else
                nkey_saved = nmemo ? copy(nkey) : nothing
                pn[k], en[k], cs_n, cr_k = _eval_eos_cr_compressed(
                    dn[k], Tn[k], cfg, Ynk, xnk, lte_tab,
                    Enk, rn[k + 1] - rn[k],
                    rws.N_col_H_n[k], rws.N_col_He1_n[k], rws.N_col_He2_n[k],
                    pre_nk, (θ == 1.0 && reuse_cr)
                )
                nmemo && lresp_nstore!(lcache.entries[k], nkey_saved, Float64(pval(pn[k])), Float64(pval(en[k])), cfg)
            end
        end
        pθ[k] = θ * pn[k] + (1.0 - θ) * old.p_gas[k]
        eθ[k] = θ * en[k] + (1.0 - θ) * old.e_int[k]
        if θ == 1.0
            csθ[k] = cs_n
            rws.p_eos_θ[k] = pn[k]
            rws.u_eos_θ[k] = en[k]
            reuse_cr && _store_cr_trip!(rws, k, ng, cr_k)
        elseif merge_f64
            csθ[k] = cs_m
            rws.p_eos_θ[k] = p_m
            rws.u_eos_θ[k] = u_m
            reuse_cr && _store_cr_trip!(rws, k, ng, cr_m)
        elseif ent_θ !== nothing
            csθ[k] = cs_c
            rws.p_eos_θ[k] = convert(T, ent_θ.y[1])
            rws.u_eos_θ[k] = convert(T, ent_θ.y[2])
            reuse_cr && _store_cr_trip!(rws, k, ng, cr_c)
        else
            rws.p_eos_θ[k], rws.u_eos_θ[k], csθ[k], cr_θ = _eval_eos_cr_compressed(
                dθ[k], Tθ[k], cfg, Yθk, xθk, lte_tab,
                Eθk, rθ[k + 1] - rθ[k],
                N_col_H_θ_vec[k], N_col_He1_θ_vec[k], N_col_He2_θ_vec[k],
                pre_θk, reuse_cr
            )
            reuse_cr && _store_cr_trip!(rws, k, ng, cr_θ)
        end
        if ltdc
            Pt_n   = tdc_pturb(wn[k], wn[k + 1], dn[k], tdc_par)
            Ptθ[k] = θ * Pt_n + (1.0 - θ) * old.P_turb[k]
        end
    end
    return nothing
end

@noinline function _resid_pre_rad_range!(rws::_ResidWS{T}, old::OldStageData, cfg::TitanConfig,
                               av_act::Union{Nothing,Vector{Bool}}, av_frz::Union{Nothing,Vector{Bool}},
                               θ::Float64, cA_av::Float64, outer_has_row::Bool,
                               nz::Int, ng::Int, sph::Bool, lrad::Bool, lcond::Bool, is_lag::Bool,
                               k1::Int, k2::Int, j1::Int, j2::Int) where {T<:Real}
    rθ = rws.rθ; rcθ = rws.rcθ; uθ = rws.uθ; ur = rws.ur
    Aθ = rws.Aθ; dVθ = rws.dVθ; dθ = rws.dθ; Tθ = rws.Tθ; eθ = rws.eθ; csθ = rws.csθ
    qf_av = rws.qf_av; r3z = rws.r3z; av_heat = rws.av_heat
    dmdt = rws.dmdt; e_face = rws.e_face
    Yθ = rws.Yθ; X_z = rws.X_z; Y_z = rws.Y_z; kcond = rws.kcond
    Fn = rws.Fn; Fθ = rws.Fθ

    @inbounds for k in k1:k2
        uork = !sph ? zero(T) : ((cfg.mesh.regular_centre && k == 1) ? uθ[2] / rθ[2] : uθ[k] / rθ[k])
        qf_k, _, act_k = av_stress(cfg.hydro, rθ[k], rθ[k + 1], uθ[k], uθ[k + 1], uork, dθ[k], csθ[k],
                                   Aθ[k], Aθ[k + 1], dVθ[k], sph;
                                   frozen = (T === Float64 && av_frz !== nothing) ? av_frz[k] : nothing)
        (T === Float64 && av_act !== nothing) && (av_act[k] = act_k)
        r3_k = sph ? rcθ[k] * rcθ[k] * rcθ[k] : one(T)
        r3z[k] = r3_k
        cfg.hydro.hydrostatic && (qf_k = zero(T))
        qf_av[k] = qf_k
        vlo = k == 1 ? Aθ[1] * uθ[1] : (sph ? cA_av * r3_k * uθ[k] / rθ[k] : uθ[k])
        vhi = (k == nz && !outer_has_row) ? Aθ[nz + 1] * uθ[nz + 1] :
              (sph ? cA_av * r3_k * uθ[k + 1] / rθ[k + 1] : uθ[k + 1])
        av_heat[k] = qf_k * (vhi - vlo)

        Yck = view(Yθ, :, k)
        _, z2y_c, X_c, Y_c = comp_moments(T, cfg, Yck)
        X_z[k] = X_c; Y_z[k] = Y_c
        if lcond
            if T <: ForwardDiff.Dual && _no_partials(dθ[k]) && _no_partials(Tθ[k]) && _no_partials(X_c) && _no_partials(Y_c) && _no_partials(z2y_c)
                kcond[k] = convert(T, kappa_cond_comp(pval(dθ[k]), pval(Tθ[k]), pval(X_c), pval(Y_c), pval(z2y_c)))
            else
                kcond[k] = kappa_cond_comp(dθ[k], Tθ[k], X_c, Y_c, z2y_c)
            end
        else
            kcond[k] = zero(T)
        end
    end

    jf_lo = max(j1, 2)
    jf_hi = min(j2, nz)
    @inbounds for j in jf_lo:jf_hi
        if is_lag
            dmdt[j]   = zero(T)
            e_face[j] = zero(T)
        else
            rho_f     = graded_face(dθ, rθ, rcθ, ur[j], j, nz)
            dmdt[j]   = Aθ[j] * ur[j] * rho_f
            e_face[j] = graded_face(eθ, rθ, rcθ, ur[j], j, nz)
        end
    end

    if lrad
        @inbounds for j in j1:j2, g in 1:ng
            Fθ[g, j] = θ * Fn[g, j] + (1.0 - θ) * old.F[g, j]
        end
    end
    return nothing
end

function _resid_pre_rad_pfor!(rws::_ResidWS{T}, old::OldStageData, cfg::TitanConfig,
                              av_act::Union{Nothing,Vector{Bool}}, av_frz::Union{Nothing,Vector{Bool}},
                              θ::Float64, cA_av::Float64, outer_has_row::Bool,
                              nz::Int, ng::Int, sph::Bool, lrad::Bool, lcond::Bool, is_lag::Bool,
                              nw::Int) where {T<:Real}
    nb = nz + 1
    titan_pfor(nw) do w
        k1 = ((w - 1) * nz) ÷ nw + 1
        k2 = (w * nz) ÷ nw
        j1 = ((w - 1) * nb) ÷ nw + 1
        j2 = (w * nb) ÷ nw
        _resid_pre_rad_range!(rws, old, cfg, av_act, av_frz, θ, cA_av, outer_has_row,
                              nz, ng, sph, lrad, lcond, is_lag, k1, k2, j1, j2)
    end
    return nothing
end

function _resid_nuc_pfor!(rws::_ResidWS{T}, cfg::TitanConfig, lcache::Union{Nothing,LRespCache},
                          proc_z::Union{Nothing,Matrix{Float64}}, nz::Int, ny::Int) where {T<:Real}
    dθ = rws.dθ; Tθ = rws.Tθ; Yθ = rws.Yθ
    Ydot_z = rws.Ydot_z; eps_n_z = rws.eps_n_z
    titan_pfor(nz) do k
        if pval(Tθ[k]) < NUCLEAR_MIN_T
            @inbounds for i in 1:ny
                Ydot_z[i, k] = zero(T)
            end
            eps_n_z[k] = zero(T)
            return
        end
        Yθk = view(Yθ, :, k)
        if T <: ForwardDiff.Dual && proc_z === nothing && _no_partials(dθ[k]) && _no_partials(Tθ[k]) && _const_in(Yθk)
            ent = lcache === nothing ? nothing : lcache.entries[k]
            nuckey = _get_key_buf()
            _key_push!(nuckey, dθ[k]); _key_push!(nuckey, Tθ[k]); _key_push!(nuckey, Yθk)
            if ent !== nothing && ent.nuc_owner === cfg && ent.nuc_key == nuckey && ent.nuc_val !== nothing
                Yd_f, ep_f = ent.nuc_val::Tuple{Vector{Float64},Float64}
            else
                nuckey_saved = ent === nothing ? nuckey : copy(nuckey)
                Yd_f = Vector{Float64}(undef, ny)
                Yf = Float64[pval(y) for y in Yθk]
                ep_f, _ = network_rates!(Yd_f, Float64(pval(dθ[k])), Float64(pval(Tθ[k])), Yf)
                if ent !== nothing && isfinite(ep_f) && all(isfinite, Yd_f)
                    ent.nuc_key = nuckey_saved; ent.nuc_owner = cfg; ent.nuc_val = (Yd_f, ep_f)
                end
            end
            @inbounds for i in 1:ny; Ydot_z[i, k] = convert(T, Yd_f[i]); end
            eps_n_z[k] = convert(T, ep_f)
        else
            εk, _ = network_rates!(view(Ydot_z, :, k), dθ[k], Tθ[k], Yθk;
                                   proc_out = proc_z === nothing ? nothing : view(proc_z, :, k))
            eps_n_z[k] = εk
        end
    end
    return nothing
end

@noinline function _resid_uz_avchi_range!(rws::_ResidWS{T}, cfg::TitanConfig,
                                nz::Int, ng::Int, lrad::Bool, use_m1_uv::Bool,
                                k1::Int, k2::Int, j1::Int, j2::Int) where {T<:Real}
    rθ = rws.rθ; uθ = rws.uθ; dmdt = rws.dmdt; dm_z = rws.dm_z; u_z = rws.u_z
    @inbounds for k in k1:k2
        dm_zk = 0.5 * (dmdt[k] + dmdt[k + 1])
        dm_z[k] = dm_zk
        du_k = uθ[k + 1] - uθ[k]
        dks_k = _kinetic_divergence(dmdt,uθ,k,nz)
        abs_dmz = value(dm_zk) >= 0.0 ? dm_zk : -dm_zk
        Dk_adv  = abs_dmz * (du_k * du_k)
        dks_pos = 0.5 * (dks_k + sqrt(dks_k * dks_k + 1.0e-200))
        psi_max = 0.5 - (dks_pos - 0.5e-100) / (Dk_adv + 1.0e-100)
        phi_max = 0.5 * (psi_max + sqrt(psi_max * psi_max + 1.0e-16))
        if value(dm_zk) >= 0.0
            if k > 1
                sL = (uθ[k] - uθ[k - 1]) / (rθ[k] - rθ[k - 1])
                sR = du_k / (rθ[k + 1] - rθ[k])
                phi = _momentum_fraction(sL,sR,phi_max)
                u_z[k] = uθ[k] + phi * du_k
            else
                u_z[k] = uθ[k]
            end
        else
            if k < nz
                sL = du_k / (rθ[k + 1] - rθ[k])
                sR = (uθ[k + 2] - uθ[k + 1]) / (rθ[k + 2] - rθ[k + 1])
                phi = _momentum_fraction(sL,sR,phi_max)
                u_z[k] = uθ[k + 1] - phi * du_k
            else
                u_z[k] = uθ[k + 1]
            end
        end
    end

    if lrad
        nb = nz + 1
        chi_m = rws.chi_m; sig_s_m = rws.sig_s_m; dmθ = rws.dmθ; Aθ = rws.Aθ; dVθ = rws.dVθ
        h_edd = rws.h_edd; Eθ = rws.Eθ; emiss = rws.emiss; kap_E = rws.kap_E
        avchi = rws.avchi; chi_mom = rws.chi_mom
        w_uv_f = rws.w_uv_f; h_cone_c_f = rws.h_cone_c_f
        slab_flux = cfg.radiation.slab_flux
        edges_ev  = cfg.radiation.edges_ev
        @inbounds for j in j1:j2
            if j == 1
                for g in 1:ng
                    c1 = chi_m[g, 1]
                    avchi[g, 1]   = c1
                    chi_mom[g, 1] = c1
                end
            elseif j == nb
                for g in 1:ng
                    cn = chi_m[g, nz]
                    avchi[g, nb]   = cn
                    chi_mom[g, nb] = cn
                end
            else
                has_wuv = use_m1_uv && value(w_uv_f[j]) > 0.0
                Mj_uv   = has_wuv ? (0.5 * (dmθ[j - 1] + dmθ[j])) : zero(T)
                Ash_p   = has_wuv ? (dVθ[j] / (rθ[j + 1] - rθ[j])) : zero(T)
                for g in 1:ng
                    av_gj = _absorbing_front_chi(
                        chi_m[g, j - 1], chi_m[g, j], sig_s_m[g, j - 1], sig_s_m[g, j],
                        dmθ[j - 1], dmθ[j], Aθ[j], h_edd[g, j], slab_flux,
                        Eθ[g, j - 1], Eθ[g, j], emiss[g, j - 1], emiss[g, j], kap_E[g, j - 1], kap_E[g, j])
                    avchi[g, j] = av_gj
                    if has_wuv && g >= 2 && edges_ev[g - 1] >= 13.5
                        tau_sc_j = (0.5 * dmθ[j - 1] * sig_s_m[g, j - 1] + 0.5 * dmθ[j] * sig_s_m[g, j]) / Aθ[j]
                        tau_a_p  = (kap_E[g, j] * dmθ[j]) / (h_cone_c_f[j + 1] * Ash_p)
                        abs_p    = value(tau_a_p) >= 250.0 ? one(T) : (value(tau_a_p) <= 0.0 ? zero(T) : -expm1(-tau_a_p))
                        chi_uv_j = (Aθ[j] / Mj_uv) * (tau_sc_j + abs_p)
                        chi_mom[g, j] = (one(T) - w_uv_f[j]) * av_gj + w_uv_f[j] * chi_uv_j
                    else
                        chi_mom[g, j] = av_gj
                    end
                end
            end
        end
    end
    return nothing
end

function _resid_uz_avchi_pfor!(rws::_ResidWS{T}, cfg::TitanConfig,
                               nz::Int, ng::Int, lrad::Bool, use_m1_uv::Bool,
                               nw::Int) where {T<:Real}
    nb = nz + 1
    titan_pfor(nw) do w
        k1 = ((w - 1) * nz) ÷ nw + 1
        k2 = (w * nz) ÷ nw
        j1 = ((w - 1) * nb) ÷ nw + 1
        j2 = (w * nb) ÷ nw
        _resid_uz_avchi_range!(rws, cfg, nz, ng, lrad, use_m1_uv, k1, k2, j1, j2)
    end
    return nothing
end

@noinline function _resid_faces_range!(R::AbstractVector{T}, δ::AbstractVector{T}, rws::_ResidWS{T},
                             old::OldStageData, cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                             u_grid_prescribed::Union{Nothing,Vector{Float64}},
                             E_cmb::Vector{Float64}, E_in_rad::Vector{Float64}, F_in_rad::Vector{Float64}, bath_dipole::Vector{Float64},
                             dt::Float64, cA_av::Float64,
                             nz::Int, ng::Int, ns::Int, ny::Int, neqn::Int,
                             sph::Bool, lrad::Bool, lchem::Bool, lnuc::Bool, ltdc::Bool, lcond::Bool,
                             is_lag::Bool, joint_nuc::Bool, use_m1_cone::Bool, use_m1_uv::Bool,
                             j1::Int, j2::Int) where {T<:Real}
    nb = nz + 1
    rn = rws.rn; mn = rws.mn; un = rws.un; En = rws.En; Fn = rws.Fn; dn = rws.dn
    rθ = rws.rθ; rcθ = rws.rcθ; uθ = rws.uθ; mθ = rws.mθ; ur = rws.ur
    Aθ = rws.Aθ; dVθ = rws.dVθ; dmn = rws.dmn; dmθ = rws.dmθ
    dθ = rws.dθ; Tθ = rws.Tθ; pθ = rws.pθ; eθ = rws.eθ; Ptθ = rws.Ptθ
    Eθ = rws.Eθ; Fθ = rws.Fθ; xθ = rws.xθ; Yθ = rws.Yθ
    qf_av = rws.qf_av; r3z = rws.r3z; dm_z = rws.dm_z; u_z = rws.u_z
    chi_m = rws.chi_m; kap_E = rws.kap_E; f_edd = rws.f_edd; h_edd = rws.h_edd
    avchi = rws.avchi; chi_mom = rws.chi_mom; g_out = rws.g_out; kcond = rws.kcond
    D_if = rws.D_if; C_mix = rws.C_mix; F_cond = rws.F_cond; R_tdc = rws.R_tdc
    w_uv_f = rws.w_uv_f; h_cone_c_f = rws.h_cone_c_f
    grav_gap = rws.grav_gap; grav_left = rws.grav_left
    E_adv_m = rws.E_adv_m; work_m = rws.work_m; tau0_m1_m = rws.tau0_m1_m; rsrc2_m1_m = rws.rsrc2_m1_m
    xf_m = rws.xf_m; Yf_bal = rws.Yf_bal
    is_m1 = cfg.radiation.closure === :m1
    compat_grav = cfg.hydro.compatible_gravity_work
    edges_ev = cfg.radiation.edges_ev

    @inbounds for j in j1:j2
        off = (j - 1) * neqn
        for r_idx in 1:neqn
            R[off + r_idx] = zero(T)
        end

        # 6a. GRID EQUATION (IR)
        if fixed_radius(cfg, bc, j, nb)
            R[off + L.ir] = rn[j] - old.r[j]
        elseif (j == 1 && bc.inner_kind == :piston) || is_lag
            R[off + L.ir] = (rn[j] - old.r[j]) / dt - uθ[j]
        elseif cfg.mesh.mode in (:prescribed, :adaptive)
            vg = u_grid_prescribed === nothing ? 0.0 : u_grid_prescribed[j]
            R[off + L.ir] = (rn[j] - old.r[j]) / dt - vg
        else
            R[off + L.ir] = rn[j] - old.r[j]
        end

        # 6b. MASS EQUATION (IM)
        R[off + L.im] = j == 1 ? (mn[1] - cfg.mesh.inner_mass) : (mn[j] - mn[j - 1] - dmn[j - 1])

        # 6h. TDC TURBULENT VELOCITY ROW (IW)
        if ltdc
            R[off + L.iw] = R_tdc[j]
        end

        # 6d. GAS MOMENTUM + FACE FLUXES
        if j == 1
            R[L.iu]   = un[1] - inner_velocity(cfg, bc)
            C_mix[1]  = zero(T)
            F_cond[1] = zero(T)
            if lrad
                for g in 1:ng
                    iF = idx_F(L, g)
                    E_adv_m[g, 1] = zero(T)
                    work_m[g, 1]  = Aθ[1] * uθ[1] * (f_edd[g, 1] * Eθ[g, 1])
                    if bc.rad_inner == :reflect || cfg.mesh.regular_centre
                        R[iF] = Fn[g, 1]
                    elseif bc.rad_inner == :flux
                        R[iF] = Fn[g, 1] - F_in_rad[g]
                    else
                        R[iF] = Fn[g, 1] + 0.5 * C_LIGHT * (En[g, 1] - E_in_rad[g])
                    end
                end
            end
            if lchem
                for s in 1:ns
                    xf_m[s, 1] = xθ[s, 1]
                end
            end
            if lnuc
                for i in 1:ny
                    Yf_bal[i, 1] = Yθ[i, 1]
                end
            end
        elseif j == nb
            C_mix[nb]  = zero(T)
            F_cond[nb] = zero(T)
            R[off + L.id] = δ[off + L.id]
            R[off + L.it] = δ[off + L.it]

            prescribed_u = outer_velocity(bc)
            if prescribed_u !== nothing
                R[off + L.iu] = un[nb] - prescribed_u
            else
                Mb_n = 0.5 * dmn[nz]
                Mb_o = 0.5 * old.dm[nz]
                Mb_θ = 0.5 * dmθ[nz]
                m_gb = bc.ext_halo === nothing ? mθ[nb] : (mθ[nb] + halo_mass(bc.ext_halo, rθ[nb]))
                g_b  = grav_accel(rθ[nb], m_gb, dθ[nz], pθ[nz] + Ptθ[nz], eθ[nz], cfg.hydro.gravity, sph)
                rad_frc = zero(T)
                if lrad
                    for g in 1:ng
                        rad_frc += chi_mom[g, nb] * Fθ[g, nb] / C_LIGHT
                    end
                end
                av_b = -(sph ? cA_av / rθ[nb] : one(T)) * r3z[nz] * qf_av[nz]
                w_b = if cfg.hydro.hydrostatic
                    Aθ[nb] * (bc.p_outer - (pθ[nz] + Ptθ[nz])) + g_b * Mb_θ - rad_frc * Mb_θ
                else
                    (Mb_n * un[nb] - Mb_o * old.u[nb]) / dt -
                    dm_z[nz] * u_z[nz] +
                    Aθ[nb] * (bc.p_outer - (pθ[nz] + Ptθ[nz])) +
                    av_b +
                    g_b * Mb_θ -
                    rad_frc * Mb_θ
                end
                if cfg.hydro.hydrostatic
                    R[off + L.ir] = w_b
                    R[off + L.iu] = (rn[nb] - old.r[nb]) / dt - uθ[nb]
                else
                    R[off + L.iu] = w_b
                end
            end

            if lrad
                for g in 1:ng
                    ie = idx_E(L, g)
                    iF = idx_F(L, g)
                    R[off + ie] = δ[off + ie]
                    E_adv_m[g, nb] = bc.outer_kind == :inflow ? Aθ[nb] * ur[nb] * (value(ur[nb]) < 0.0 ? T(E_cmb[g]) : Eθ[g, nz]) : zero(T)
                    work_m[g, nb]  = Aθ[nb] * uθ[nb] * (f_edd[g, nz] * Eθ[g, nz])
                    if bc.rad_outer == :reflect
                        R[off + iF] = Fn[g, nb]
                    elseif bc.rad_outer == :marshak
                        R[off + iF] = Fn[g, nb] - 0.5 * C_LIGHT * (En[g, nz] - E_cmb[g])
                    else
                        out_flx = is_m1 ? (g_out[g] * (En[g, nz] - E_cmb[g])) :
                                          _outer_flux_over_c(g_out[g], En[g, nz], E_cmb[g])
                        R[off + iF] = Fn[g, nb] + un[nb] * bath_dipole[g] - C_LIGHT * out_flx
                    end
                end
            end
            if lchem
                inflow_x = bc.outer_kind == :inflow && value(ur[nb]) < 0.0 && bc.x_outer !== nothing
                for s in 1:ns
                    ix = idx_x(L, s)
                    R[off + ix] = δ[off + ix]
                    xf_m[s, nb] = (inflow_x && s <= length(bc.x_outer)) ? T(bc.x_outer[s]) : xθ[s, nz]
                end
            end
            if lnuc
                inflow_y = bc.outer_kind == :inflow && value(ur[nb]) < 0.0 && bc.Y_outer !== nothing
                for i in 1:ny
                    iy = idx_Y(L, i)
                    R[off + iy] = δ[off + iy]
                    Yf_bal[i, nb] = (inflow_y && i <= length(bc.Y_outer)) ? T(bc.Y_outer[i]) : Yθ[i, nz]
                end
            end
        else
            # Interior face 2 <= j <= nz
            rho_f    = 0.5 * (dθ[j - 1] + dθ[j])
            C_mix[j] = (ltdc && (lchem || lnuc)) ? (Aθ[j] * rho_f * D_if[j] / (rcθ[j] - rcθ[j - 1])) : zero(T)
            F_cond[j] = lcond ? electron_conduction_flux(Tθ[j - 1], Tθ[j], kcond[j - 1], kcond[j],
                                                         dmθ[j - 1], dmθ[j], Aθ[j]) : zero(T)
            if compat_grav
                grav_gap[j], grav_left[j] = gravity_face_work(rθ, mθ, uθ, dmθ, rws.dmdt, bc.ext_halo, j)
            end

            Mj_n = 0.5 * (dmn[j - 1] + dmn[j])
            Mj_o = 0.5 * (old.dm[j - 1] + old.dm[j])
            Mj_θ = 0.5 * (dmθ[j - 1] + dmθ[j])

            P_tot = 0.5 * (pθ[j - 1] + Ptθ[j - 1] + pθ[j] + Ptθ[j])
            e_tot = 0.5 * (eθ[j - 1] + eθ[j])
            if lrad
                P_rad_m, E_rad_m = _radiation_moments(f_edd, Eθ, j - 1)
                P_rad_p, E_rad_p = _radiation_moments(f_edd, Eθ, j)
                P_tot += 0.5 * (P_rad_m + P_rad_p)
                e_tot += 0.5 * (E_rad_m / dθ[j - 1] + E_rad_p / dθ[j])
            end
            m_gj = bc.ext_halo === nothing ? mθ[j] : (mθ[j] + halo_mass(bc.ext_halo, rθ[j]))
            g_j  = grav_accel(rθ[j], m_gj, rho_f, P_tot, e_tot, cfg.hydro.gravity, sph)

            rad_frc = zero(T)
            if lrad
                for g in 1:ng
                    rad_frc += chi_mom[g, j] * Fθ[g, j] / C_LIGHT
                end
            end
            p_eff_lo = pθ[j - 1] + Ptθ[j - 1]
            p_eff_hi = pθ[j]     + Ptθ[j]
            av_frc   = (sph ? cA_av / rθ[j] : one(T)) * (r3z[j] * qf_av[j] - r3z[j - 1] * qf_av[j - 1])

            w_mom = if cfg.hydro.hydrostatic
                Aθ[j] * (p_eff_hi - p_eff_lo) + g_j * Mj_θ - rad_frc * Mj_θ
            else
                (Mj_n * un[j] - Mj_o * old.u[j]) / dt +
                (dm_z[j] * u_z[j] - dm_z[j - 1] * u_z[j - 1]) +
                Aθ[j] * (p_eff_hi - p_eff_lo) +
                av_frc +
                g_j * Mj_θ -
                rad_frc * Mj_θ
            end
            if cfg.hydro.hydrostatic
                R[off + L.ir] = w_mom
                R[off + L.iu] = (rn[j] - old.r[j]) / dt - uθ[j]
            else
                R[off + L.iu] = w_mom
            end

            if lrad
                rho_f_n = 0.5 * (dn[j - 1] + dn[j])
                rho_f_o = 0.5 * (old.rho[j - 1] + old.rho[j])
                same_u  = (value(ur[j]) >= 0) == (value(uθ[j]) >= 0)
                Ash_m   = is_m1 ? (dVθ[j - 1] / (rθ[j] - rθ[j - 1])) : zero(T)
                for g in 1:ng
                    iF = idx_F(L, g)
                    qs = vefq(f_edd[g, j - 1], f_edd[g, j], rθ[j - 1], rθ[j], rθ[j + 1], sph)
                    left  = f_edd[g, j - 1] * Eθ[g, j - 1] / qs
                    right = qs * f_edd[g, j] * Eθ[g, j]
                    R_mom_rad = ((Mj_n * Fn[g, j] / rho_f_n) - (Mj_o * old.F[g, j] / rho_f_o)) / (C_LIGHT * C_LIGHT * dt) +
                                Aθ[j] * (right - left) +
                                Mj_θ * avchi[g, j] * Fθ[g, j] / C_LIGHT

                    is_ion_uv = use_m1_uv && g >= 2 && edges_ev[g - 1] >= 13.5
                    tau0_j  = use_m1_cone ? tau0_m1_m[g, j]  : zero(T)
                    rsrc2_j = use_m1_cone ? rsrc2_m1_m[g, j] : zero(T)
                    wt = if is_m1
                        wt_m1 = if use_m1_cone && value(tau0_j) > 0.5
                            dm_t   = dθ[j - 1] * chi_m[g, j - 1] * (rθ[j] - rθ[j - 1])
                            dp_t   = dθ[j]     * chi_m[g, j]     * (rθ[j + 1] - rθ[j])
                            w_core = smooth_ramp(tau0_j, 0.5, 3.0)
                            flux_tie_weight(0.5 * (dm_t + dp_t), cfg.radiation.flux_tie_lo, cfg.radiation.flux_tie_hi) * w_core
                        else
                            zero(T)
                        end
                        (is_ion_uv && value(w_uv_f[j]) > 0.0) ? (one(T) - (one(T) - wt_m1) * (one(T) - w_uv_f[j])) : wt_m1
                    else
                        _face_tie(rws, g, j, cfg.radiation)
                    end
                    Eg_v = view(Eθ, g, :)
                    Ew = _radiation_face_energy(Eg_v, rθ, rcθ, uθ[j], j, nz)
                    if is_lag
                        E_adv_m[g, j] = zero(T)
                    else
                        Ea = same_u ? Ew : _radiation_face_energy(Eg_v, rθ, rcθ, ur[j], j, nz)
                        E_adv_m[g, j] = Aθ[j] * ur[j] * Ea
                    end
                    work_m[g, j] = _face_work(rws, j, f_edd[g, j - 1], f_edd[g, j], left, right, Ew, wt)
                    if value(wt) > 0.0
                        R_tie = if is_m1
                            E_bg_g = bc.rad_outer === :cmb ? E_cmb[g] : 0.0
                            if is_ion_uv && value(w_uv_f[j]) > 0.0
                                h_m1    = _cone_h_from_rsrc2(rsrc2_j, rθ[j])
                                hc_j    = h_cone_c_f[j]
                                tau_am  = (kap_E[g, j - 1] * dmθ[j - 1]) / (hc_j * Ash_m)
                                fac_uv  = _bernoulli_atten(tau_am) * hc_j
                                fac_eff = value(w_uv_f[j]) >= 1.0 ? fac_uv : ((one(T) - w_uv_f[j]) * h_m1 + w_uv_f[j] * fac_uv)
                                target  = fac_eff * (Ash_m / Aθ[j]) * (Eθ[g, j - 1] - E_bg_g)
                            else
                                h_cone = _cone_h_from_rsrc2(rsrc2_j, rθ[j])
                                target = h_cone * (Ash_m / Aθ[j]) * (Eθ[g, j - 1] - E_bg_g)
                            end
                            Aθ[j] * ((Fθ[g, j] + uθ[j] * bath_dipole[g]) / C_LIGHT - target)
                        else
                            target = _thin_flux_over_c(h_edd[g, j], Eθ[g, j - 1], Eθ[g, j])
                            Aθ[j] * ((Fθ[g, j] + uθ[j] * bath_dipole[g]) / C_LIGHT - target)
                        end
                        R[off + iF] = (1.0 - wt) * R_mom_rad + wt * R_tie
                    else
                        R[off + iF] = R_mom_rad
                    end
                end
            end

            if lchem
                for s in 1:ns
                    xf_m[s, j] = is_lag ? zero(T) : graded_face(view(xθ, s, :), rθ, rcθ, ur[j], j, nz)
                end
            end
            if lnuc && !joint_nuc
                for i in 1:ny
                    Yf_bal[i, j] = is_lag ? zero(T) : graded_face(view(Yθ, i, :), rθ, rcθ, ur[j], j, nz)
                end
            end
        end
    end
    return nothing
end

@noinline function _resid_zones_range!(R::AbstractVector{T}, rws::_ResidWS{T},
                             st::SimState, old::OldStageData, sc::NewtonScales,
                             cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                             E_cmb::Vector{Float64}, bath_dipole::Vector{Float64},
                             line_loss, dt::Float64, θ::Float64,
                             nz::Int, ng::Int, ns::Int, ny::Int, neqn::Int,
                             lrad::Bool, lchem::Bool, lnuc::Bool, has_nuc::Bool, ltdc::Bool, lcond::Bool,
                             is_lag::Bool, k1::Int, k2::Int) where {T<:Real}
    mn = rws.mn; un = rws.un; dn = rws.dn; en = rws.en
    En = rws.En; xn = rws.xn; Yn = rws.Yn
    rθ = rws.rθ; uθ = rws.uθ; Aθ = rws.Aθ; dVn = rws.dVn; dVθ = rws.dVθ
    dmn = rws.dmn; dmθ = rws.dmθ; dθ = rws.dθ; Tθ = rws.Tθ; pθ = rws.pθ
    Fθ = rws.Fθ; xθ = rws.xθ; Yθ = rws.Yθ
    av_heat = rws.av_heat; dmdt = rws.dmdt; e_face = rws.e_face; dm_z = rws.dm_z; u_z = rws.u_z
    chi_mom = rws.chi_mom; Λ_line = rws.Λ_line; dx_dt = rws.dx_dt
    Ydot_z = rws.Ydot_z; eps_n_z = rws.eps_n_z
    F_conv = rws.F_conv; Q_gas = rws.Q_gas; F_cond = rws.F_cond; C_mix = rws.C_mix
    grav_gap = rws.grav_gap; grav_left = rws.grav_left
    E_adv_m = rws.E_adv_m; work_m = rws.work_m; xf_m = rws.xf_m; Yf_bal = rws.Yf_bal
    m1_pos_xch  = cfg.radiation.closure === :m1
    comp_xch    = cfg.radiation.compensated_exchange
    compat_grav = cfg.hydro.compatible_gravity_work
    outer_free  = bc.outer_kind in (:free, :constant_p)
    n_elo       = size(st.E_lo, 1)

    @inbounds for k in k1:k2
        off  = (k - 1) * neqn
        mn_k = dmn[k]
        mo_k = old.dm[k]

        # 6c. CONTINUITY EQUATION (ID)
        R[off + L.id] = _mass_storage(dn[k], dVn[k], old.gas[k], rws.rho_lo[k]) / dt + dmdt[k + 1] - dmdt[k]

        # 6e. COMPATIBLE INTERNAL-ENERGY GAS ROW (IT)
        c_lo = (k > 1) ? 1.0 : 0.0
        c_hi = (k < nz || outer_free) ? 1.0 : 0.0
        du2_active = c_lo * (un[k] - old.u[k])^2 + c_hi * (un[k + 1] - old.u[k + 1])^2

        e_kin_t = cfg.hydro.hydrostatic ? zero(T) :
            (-(2.0 * θ - 1.0) * 0.125 * (mn_k + mo_k) +
             (θ^2 - θ + 0.5) * 0.25 * (mn_k - mo_k)) * du2_active / dt

        e_kin_adv = if cfg.hydro.hydrostatic || is_lag
            zero(T)
        else
            -dm_z[k] * (uθ[k + 1] - uθ[k]) * (0.5 * (uθ[k] + uθ[k + 1]) - u_z[k]) + _kinetic_divergence(dmdt,uθ,k,nz)
        end

        use_rad_therm = lrad && k <= length(sc.rad_therm) && sc.rad_therm[k]
        rad_xch = zero(T)
        if lrad
            if !use_rad_therm
                for g in 1:ng
                    rad_xch += _group_exchange(rws, old, g, k, θ, comp_xch, m1_pos_xch) * dmθ[k] -
                               Λ_line[g, k] * dVθ[k]
                end
            end
        elseif lchem
            rad_xch -= Λ_line[1, k] * dVθ[k]
        end

        src_nuc = lnuc ? (eps_n_z[k] * dmθ[k]) : zero(T)
        src_nu  = zero(T)
        if cfg.microphysics.include_neutrinos
            Yk = lnuc ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
            Ye_k, z2y_k, _, _ = comp_moments(cfg, Yk)
            src_nu = eps_nu(dθ[k], Tθ[k], Ye_k, z2y_k) * dmθ[k]
        end

        conv_div = ltdc ? (Aθ[k + 1] * F_conv[k + 1] - Aθ[k] * F_conv[k]) : zero(T)
        cond_div = lcond ? (Aθ[k + 1] * F_cond[k + 1] - Aθ[k] * F_cond[k]) : zero(T)
        turb_xch = ltdc ? Q_gas[k] : zero(T)

        R_it = _internal_storage(dn[k], dVn[k], en[k], old.gas[k], rws.rho_lo[k]) / dt +
               (dmdt[k + 1] * e_face[k + 1] - dmdt[k] * e_face[k]) +
               pθ[k] * (Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k]) + av_heat[k] +
               e_kin_t + e_kin_adv + old.kstar[k] / dt +
               conv_div + cond_div - turb_xch -
               rad_xch - src_nuc + src_nu
        if line_loss !== nothing
            R_it += line_loss[k] * dVθ[k]
        end
        if compat_grav
            if k > 1
                R_it += grav_gap[k] - grav_left[k]
            end
            if k < nz
                R_it += grav_left[k + 1]
            end
            if θ != 0.5
                dm_gs = _mass_storage(dn[k], dVn[k], old.gas[k], rws.rho_lo[k])
                q_gs  = binding_quadratic(k, rθ, mn, old.m, dm_gs)
                R_it += (1 - 2θ) * q_gs / dt
            end
        end

        # 6f. MULTIGROUP LAB-FRAME RADIATION ENERGY ROWS
        if lrad
            dAu_k = Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k]
            for g in 1:ng
                ie = idx_E(L, g)
                edge = bc.rad_outer === :cmb ? bath_dipole[g] - (4 / 3) * E_cmb[g] : 0.0
                wk = work_m[g, k + 1] - work_m[g, k]
                wk = _force_work(wk, k, nz, dmθ, uθ, chi_mom, Fθ, g, bc)
                xch_g = _group_exchange(rws, old, g, k, θ, comp_xch, m1_pos_xch) * dmθ[k] -
                        Λ_line[g, k] * dVθ[k]
                edge_div = edge * dAu_k
                storage = g <= n_elo ?
                    _ir_storage(En[g, k], rws.E_lo[g, k], dVn[k], old, k, g) :
                    En[g, k] * dVn[k] - old.E_vol[g, k]
                rad_tr_g = storage / dt +
                           (Aθ[k + 1] * Fθ[g, k + 1] - Aθ[k] * Fθ[g, k]) +
                           (E_adv_m[g, k + 1] - E_adv_m[g, k]) +
                           wk + edge_div
                R[off + ie] = rad_tr_g + xch_g
                if use_rad_therm
                    R_it += rad_tr_g
                end
            end
        end
        R[off + L.it] = R_it

        # 6g. COUPLED PRIMORDIAL CHEMICAL SPECIES CONTINUITY ROWS
        if lchem
            cm_lo = (k > 1 && ltdc) ? C_mix[k] : zero(T)
            cm_hi = (k < nz && ltdc) ? C_mix[k + 1] : zero(T)
            for s in 1:ns
                ix    = idx_x(L, s)
                fm_lo = k > 1  ? (ltdc ? (-cm_lo * (xθ[s, k] - xθ[s, k - 1])) : zero(T)) : zero(T)
                fm_hi = k < nz ? (ltdc ? (-cm_hi * (xθ[s, k + 1] - xθ[s, k])) : zero(T)) : zero(T)
                R[off + ix] = (mn_k * xn[s, k] - mo_k * old.x_chem[s, k]) / dt +
                              (dmdt[k + 1] * xf_m[s, k + 1] - dmdt[k] * xf_m[s, k]) +
                              (fm_hi - fm_lo) -
                              dmθ[k] * dx_dt[s, k]
            end
        end

        # 6g-nuc. COUPLED NUCLEAR ISOTOPE CONTINUITY ROWS
        if lnuc
            cm_lo = (k > 1 && ltdc) ? C_mix[k] : zero(T)
            cm_hi = (k < nz && ltdc) ? C_mix[k + 1] : zero(T)
            for i in 1:ny
                iy    = idx_Y(L, i)
                fm_lo = k > 1  ? (ltdc ? (-cm_lo * (Yθ[i, k] - Yθ[i, k - 1])) : zero(T)) : zero(T)
                fm_hi = k < nz ? (ltdc ? (-cm_hi * (Yθ[i, k + 1] - Yθ[i, k])) : zero(T)) : zero(T)
                R[off + iy] = (mn_k * Yn[i, k] - mo_k * old.Y_nuc[i, k]) / dt +
                              (dmdt[k + 1] * Yf_bal[i, k + 1] - dmdt[k] * Yf_bal[i, k]) +
                              (fm_hi - fm_lo) -
                              dmθ[k] * Ydot_z[i, k]
            end
        end
    end
    return nothing
end

@noinline function _resid_assemble_rows_pfor!(R::AbstractVector{T}, δ::AbstractVector{T}, rws::_ResidWS{T},
                                    st::SimState, old::OldStageData, sc::NewtonScales,
                                    cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                                    u_grid_prescribed::Union{Nothing,Vector{Float64}},
                                    E_cmb::Vector{Float64}, E_in_rad::Vector{Float64}, F_in_rad::Vector{Float64}, bath_dipole::Vector{Float64},
                                    line_loss, dt::Float64, θ::Float64, cA_av::Float64,
                                    nz::Int, ng::Int, ns::Int, ny::Int, neqn::Int,
                                    sph::Bool, lrad::Bool, lchem::Bool, lnuc::Bool, has_nuc::Bool,
                                    ltdc::Bool, lcond::Bool, freeze_nonlocal::Bool, use_m1_uv::Bool,
                                    nw::Int) where {T<:Real}
    nb = nz + 1
    is_lag      = cfg.mesh.mode == :lagrangian
    joint_nuc   = lnuc && cfg.hydro.balanced_isotope_flux
    use_m1_cone = lrad && (cfg.radiation.closure === :m1) && sph

    if joint_nuc
        balanced_faces!(view(rws.Yf_bal, :, 1:nz), rws.Yθ, rws.rθ, rws.rcθ, rws.ur, nz)
    end

    if use_m1_cone
        dθ = rws.dθ; chi_m = rws.chi_m; rθ = rws.rθ
        tau0_m1_m = rws.tau0_m1_m; rsrc2_m1_m = rws.rsrc2_m1_m
        if freeze_nonlocal
            dr1_f = value(rθ[2]) - value(rθ[1])
            r2_2f = value(rθ[2]) * value(rθ[2])
            @inbounds for g in 1:ng
                tau0_f  = value(dθ[1]) * value(chi_m[g, 1]) * dr1_f
                rsrc2_f = (1.0 - exp(-tau0_f)) * r2_2f
                for j in 2:nz
                    tau0_m1_m[g, j]  = T(tau0_f)
                    rsrc2_m1_m[g, j] = T(rsrc2_f)
                    dtau_jf = value(dθ[j]) * value(chi_m[g, j]) * (value(rθ[j + 1]) - value(rθ[j]))
                    aj_f    = exp(-dtau_jf)
                    tau0_f += dtau_jf
                    rsrc2_f = aj_f * rsrc2_f + (1.0 - aj_f) * (value(rθ[j + 1]) * value(rθ[j + 1]))
                end
            end
        else
            dr1  = rθ[2] - rθ[1]
            r2_2 = rθ[2] * rθ[2]
            @inbounds for g in 1:ng
                tau0  = dθ[1] * chi_m[g, 1] * dr1
                rsrc2 = (one(T) - exp(-tau0)) * r2_2
                for j in 2:nz
                    tau0_m1_m[g, j]  = tau0
                    rsrc2_m1_m[g, j] = rsrc2
                    dtau_j = dθ[j] * chi_m[g, j] * (rθ[j + 1] - rθ[j])
                    aj     = exp(-dtau_j)
                    tau0  += dtau_j
                    rsrc2  = aj * rsrc2 + (one(T) - aj) * (rθ[j + 1] * rθ[j + 1])
                end
            end
        end
    end

    titan_pfor(nw) do w
        j1 = ((w - 1) * nb) ÷ nw + 1
        j2 = (w * nb) ÷ nw
        j1 <= j2 && _resid_faces_range!(R, δ, rws, old, cfg, bc, L, u_grid_prescribed,
                                        E_cmb, E_in_rad, F_in_rad, bath_dipole, dt, cA_av,
                                        nz, ng, ns, ny, neqn, sph, lrad, lchem, lnuc, ltdc, lcond,
                                        is_lag, joint_nuc, use_m1_cone, use_m1_uv, j1, j2)
    end

    titan_pfor(nw) do w
        k1 = ((w - 1) * nz) ÷ nw + 1
        k2 = (w * nz) ÷ nw
        k1 <= k2 && _resid_zones_range!(R, rws, st, old, sc, cfg, bc, L,
                                        E_cmb, bath_dipole, line_loss, dt, θ,
                                        nz, ng, ns, ny, neqn, lrad, lchem, lnuc, has_nuc, ltdc, lcond,
                                        is_lag, k1, k2)
    end
    return R
end

"""
Evaluate the full implicit residual `R` (length `neqn * (nz + 1)`) at `state ⊕ δ` for
a θ-step of duration `dt` from `old::OldStageData`.
"""
function residual!(R::AbstractVector{T}, δ::AbstractVector{T},
                   st::SimState, old::OldStageData, sc::NewtonScales,
                   cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                   dt::Float64, θ::Float64;
                   u_grid_prescribed::Union{Nothing,Vector{Float64}} = nothing,
                   prepare_h2::Bool = false,
                   freeze_nonlocal::Bool = false,
                   lresp_mode::Int = 0,
                   eos_nuc_pre = nothing,
                   tdc_F_out::Union{Nothing,AbstractVector{T}} = nothing,   # tdc_F_out: receives the TDC operator F_tdc (nb), for the FB-row merit scale
                   diag_out::Union{Nothing,AbstractDict{Symbol,Any}} = nothing) where {T<:Real}   # diag_out: write-only diagnostic sink (see `_sink!`)
    if st.nh2lev > 0 && cfg.microphysics.include_h2_ali && old.lines === nothing
        prepare_h2 && diag_out !== nothing ||
            throw(ArgumentError("Coupled H₂ residual requires a radiation field"))
    end
    lcache_in::Union{Nothing,LRespCache} = eos_nuc_pre isa LRespCache ? eos_nuc_pre : nothing
    nuc_pre_in::Union{Nothing,Tuple{Vector{EosLteNucPrecomp},Vector{EosLteNucPrecomp}}} =
        eos_nuc_pre isa Tuple{Vector{EosLteNucPrecomp},Vector{EosLteNucPrecomp}} ? eos_nuc_pre : nothing
    return _residual_core!(R, δ, st, old, sc, cfg, bc, L, dt, θ,
                           u_grid_prescribed, freeze_nonlocal, lresp_mode, lcache_in, nuc_pre_in, tdc_F_out, diag_out)
end

@noinline function _resid_vef_frozen_one!(f_new::Matrix{Float64}, h_new::Matrix{Float64}, g_new::Vector{Float64},
                                          r_f::Vector{Float64}, chi_vf_m::Matrix{Float64}, sf_gf_m::Matrix{Float64},
                                          E_cmb::Vector{Float64}, E_in_rad::Vector{Float64},
                                          in_refl::Bool, out_refl::Bool, sph::Bool, nz::Int, nb::Int, g::Int)
    f_colf = Vector{Float64}(undef, nz)
    h_colf = Vector{Float64}(undef, nb)
    I_out_f = E_cmb[g] * C_LIGHT / (4.0 * π)
    I_in_f  = E_in_rad[g] * C_LIGHT / (4.0 * π)
    res_vef = bezier_eddfac!(f_colf, h_colf, r_f, view(chi_vf_m, :, g), view(sf_gf_m, :, g);
                             I_in = I_in_f, I_out = I_out_f,
                             inner_reflect = in_refl, outer_reflect = out_refl, spherical = sph)
    g_new[g] = res_vef.g_out
    @inbounds for k in 1:nz; f_new[g, k] = f_colf[k]; end
    @inbounds for j in 1:nb; h_new[g, j] = h_colf[j]; end
    return nothing
end

@noinline function _resid_vef_frozen_pfor!(f_new::Matrix{Float64}, h_new::Matrix{Float64}, g_new::Vector{Float64},
                                           r_f::Vector{Float64}, chi_vf_m::Matrix{Float64}, sf_gf_m::Matrix{Float64},
                                           E_cmb::Vector{Float64}, E_in_rad::Vector{Float64},
                                           in_refl::Bool, out_refl::Bool, sph::Bool, nz::Int, nb::Int, ng::Int)
    titan_pfor(ng) do g
        _resid_vef_frozen_one!(f_new, h_new, g_new, r_f, chi_vf_m, sf_gf_m, E_cmb, E_in_rad, in_refl, out_refl, sph, nz, nb, g)
    end
    return nothing
end

@noinline function _resid_vef_active_one!(rws::_ResidWS{T}, E_cmb::Vector{Float64}, E_in_rad::Vector{Float64},
                                          g_ir::Int, in_refl::Bool, out_refl::Bool, sph::Bool,
                                          nz::Int, nb::Int, g::Int) where {T<:Real}
    dθ = rws.dθ; Tθ = rws.Tθ; Eθ = rws.Eθ; rθ = rws.rθ
    chi_m = rws.chi_m; kap_P = rws.kap_P; emiss = rws.emiss; sig_s_m = rws.sig_s_m
    f_edd = rws.f_edd; h_edd = rws.h_edd; g_out = rws.g_out
    chi_vol = Vector{T}(undef, nz)
    sf_g    = Vector{T}(undef, nz)
    f_col   = Vector{T}(undef, nz)
    h_col   = Vector{T}(undef, nb)
    I_out_f = E_cmb[g] * C_LIGHT / (4.0 * π)
    I_in_f  = E_in_rad[g] * C_LIGHT / (4.0 * π)
    @inbounds for k in 1:nz
        mol = g == g_ir ? rws.mol_ir[k] : nothing
        chi_vol[k], sf_g[k] = _angular_coefficients(
            dθ[k], Tθ[k], Eθ[g, k], chi_m[g, k], kap_P[g, k],
            emiss[g, k], sig_s_m[g, k], mol)
    end
    res_vef = bezier_eddfac!(f_col, h_col, rθ, chi_vol, sf_g;
                             I_in = T(I_in_f), I_out = T(I_out_f),
                             inner_reflect = in_refl, outer_reflect = out_refl, spherical = sph)
    g_out[g] = res_vef.g_out
    @inbounds for k in 1:nz; f_edd[g, k] = f_col[k]; end
    @inbounds for j in 1:nb; h_edd[g, j] = h_col[j]; end
    return nothing
end

@noinline function _resid_vef_active_pfor!(rws::_ResidWS{T}, E_cmb::Vector{Float64}, E_in_rad::Vector{Float64},
                                           g_ir::Int, in_refl::Bool, out_refl::Bool, sph::Bool,
                                           nz::Int, nb::Int, ng::Int) where {T<:Real}
    titan_pfor(ng) do g
        _resid_vef_active_one!(rws, E_cmb, E_in_rad, g_ir, in_refl, out_refl, sph, nz, nb, g)
    end
    return nothing
end

@noinline function _residual_core!(R::AbstractVector{T}, δ::AbstractVector{T},
                                   st::SimState, old::OldStageData, sc::NewtonScales,
                                   cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                                   dt::Float64, θ::Float64,
                                   u_grid_prescribed::Union{Nothing,Vector{Float64}},
                                   freeze_nonlocal::Bool,
                                   lresp_mode::Int,
                                   lcache_in::Union{Nothing,LRespCache},
                                   nuc_pre_in::Union{Nothing,Tuple{Vector{EosLteNucPrecomp},Vector{EosLteNucPrecomp}}},
                                   tdc_F_out::Union{Nothing,AbstractVector{T}},
                                   diag_out::Union{Nothing,AbstractDict{Symbol,Any}}) where {T<:Real}
    nz   = st.nz
    nb   = nz + 1
    ng   = L.ng
    length(st.rho_lo)==density_length(nz,cfg) || throw(DimensionMismatch("Density remainders"))
    if cfg.radiation.compensated_exchange
        size(st.E_lo)==(ng,nz) && old.ir !== nothing && size(old.ir.energy_lo)==(ng,nz) ||
            throw(DimensionMismatch("Missing radiation remainders for compensated exchange"))
    end
    ns   = L.ns
    ny   = L.ny
    neqn = L.neqn
    sph  = is_spherical(cfg.mesh)
    lrad = cfg.radiation.enabled && ng > 0
    lchem = ns > 0
    inc_D = lchem && cfg.microphysics.include_deuterium && ns >= 6
    lnuc  = ny == NNUC_NS && st.nnuc == NNUC_NS
    ltdc  = cfg.convection.enabled && L.iw > 0
    lte_tab = _lte_tab_for(cfg, st)
    has_nuc = st.nnuc == NNUC_NS
    rws = _resid_ws(T, nz, ng, ns, has_nuc ? NNUC_NS : 0)
    nw  = _resid_nchunks(T, nz)

    # --- 1 & 2. Unpack trial state & time-centred (θ-weighted) geometry, kinematics & EOS ---
    rn = rws.rn; mn = rws.mn; un = rws.un; wn = rws.wn
    dn = rws.dn; Tn = rws.Tn
    En = rws.En; Fn = rws.Fn; xn = rws.xn; Yn = rws.Yn
    rθ = rws.rθ; uθ = rws.uθ; mθ = rws.mθ; wθ = rws.wθ
    Aθ = rws.Aθ; ug = rws.ug; ur = rws.ur
    dVn = rws.dVn; dVθ = rws.dVθ; dmn = rws.dmn; dmθ = rws.dmθ
    rcθ = rws.rcθ; Azθ = rws.Azθ; dθ = rws.dθ; Tθ = rws.Tθ
    Eθ  = rws.Eθ;  xθ  = rws.xθ;  Yθ = rws.Yθ
    pn  = rws.pn;  en  = rws.en;  pθ = rws.pθ;  eθ = rws.eθ
    csθ = rws.csθ; Ptθ = rws.Ptθ
    tdc_par = _tdc_par(cfg)
    reuse_cr = lchem
    if reuse_cr
        ng <= CR_SUMMARY_MAXG ? fill!(rws.cr_trips, nothing) : fill!(rws.cr_trips_full, nothing)
    end

    if nw > 1
        _resid_unpack_geom_pfor!(rws, δ, st, old, sc, cfg, L, dt, θ,
                                 nz, ng, ns, ny, neqn, sph, lrad, lchem, inc_D,
                                 lnuc, has_nuc, ltdc, nw)
    else
        _resid_unpack_geom_range!(rws, δ, st, old, sc, cfg, L, dt, θ,
                                  nz, ng, ns, ny, neqn, sph, lrad, lchem, inc_D,
                                  lnuc, has_nuc, ltdc, 1, nb)
    end

    # Outward cumulative Lyman-line columns N_col_s[k] = Σ_{m≥k} n_s[m] Δr[m] (matching N_H2_col!)
    # Use concrete `rws.N_col_*` / `rws.N_out_*` arrays directly (avoiding multi-arg Union{Nothing,Vector} dynamic dispatch).
    if lchem
        X_p = cfg.microphysics.x_primordial
        Y_p = cfg.microphysics.y_primordial
        if θ == 1.0
            accum_lyman_cols!(rws.N_col_H_n, rws.N_col_He1_n, rws.N_col_He2_n,
                              rws.N_out_H_θ, rws.N_out_He1_θ, rws.N_out_He2_θ,
                              rn, dn, xn, X_p, Y_p, inc_D, freeze_nonlocal;
                              Y_nuc = has_nuc ? Yn : nothing)
        else
            accum_lyman_cols!(rws.N_col_H_n, rws.N_col_He1_n, rws.N_col_He2_n,
                              nothing, nothing, nothing,
                              rn, dn, xn, X_p, Y_p, inc_D, freeze_nonlocal;
                              Y_nuc = has_nuc ? Yn : nothing)
            accum_lyman_cols!(rws.N_col_H_θ, rws.N_col_He1_θ, rws.N_col_He2_θ,
                              rws.N_out_H_θ, rws.N_out_He1_θ, rws.N_out_He2_θ,
                              rθ, dθ, xθ, X_p, Y_p, inc_D, freeze_nonlocal;
                              Y_nuc = has_nuc ? Yθ : nothing)
        end
    else
        fill!(rws.N_col_H_n, zero(T))
        fill!(rws.N_col_He1_n, zero(T))
        fill!(rws.N_col_He2_n, zero(T))
        if θ != 1.0
            fill!(rws.N_col_H_θ, zero(T))
            fill!(rws.N_col_He1_θ, zero(T))
            fill!(rws.N_col_He2_θ, zero(T))
        end
        fill!(rws.N_out_H_θ, zero(T))
        fill!(rws.N_out_He1_θ, zero(T))
        fill!(rws.N_out_He2_θ, zero(T))
    end
    N_col_H_θ_vec   = θ == 1.0 ? rws.N_col_H_n   : rws.N_col_H_θ
    N_col_He1_θ_vec = θ == 1.0 ? rws.N_col_He1_n : rws.N_col_He1_θ
    N_col_He2_θ_vec = θ == 1.0 ? rws.N_col_He2_n : rws.N_col_He2_θ

    N_H2_col = rws.N_H2_col
    fill!(N_H2_col, zero(T))
    lchem && _accum_h2_col!(N_H2_col, rθ, dθ, xθ, cfg.microphysics.x_primordial, freeze_nonlocal;
                            Y_nuc = has_nuc ? Yθ : nothing)
    # Per-zone exact memo of the Float64 linear-response base pass (shared by the zone EOS and the TDC block;
    # persistent across residual!/jv_ad!/assemble_band! calls when supplied through `eos_nuc_pre`)
    lcache = (ltdc && lchem) ? (lcache_in !== nothing ? lcache_in : LRespCache(nz)) : nothing
    merge_f64 = lcache !== nothing && T === Float64 && cfg.microphysics.eos != :ideal
    dual_skip = lcache !== nothing && T !== Float64 && cfg.microphysics.eos != :ideal
    nmemo = lcache !== nothing && θ != 1.0 && cfg.microphysics.eos != :ideal   # n-state (p, e) memo (the θ-state is the base entry)

    _resid_eos_zone_pfor!(rws, old, cfg, lte_tab, tdc_par, θ, nz, ng, ns,
                          lrad, ltdc, reuse_cr, merge_f64, dual_skip, nmemo,
                          lcache, nuc_pre_in, N_col_H_θ_vec, N_col_He1_θ_vec, N_col_He2_θ_vec)

    _sink!(diag_out, :cs, csθ); _sink!(diag_out, :p_gas, pθ); _sink!(diag_out, :e_int, eθ); _sink!(diag_out, :P_turb, Ptθ)
    _sink!(diag_out, :dm, dmθ)
    # Copy only the direct atomic derivatives for the held-gas check.
    # The full atom path above the summary group limit retains the
    # original continuum-only proposal. All groups enter the residual.
    if diag_out !== nothing && cfg.solver.correct_thermal_groups && reuse_cr && ng <= CR_SUMMARY_MAXG
        slopes = zeros(ng,nz)
        for k in 1:nz
            trip = rws.cr_trips[k]
            if trip !== nothing && trip.line_slope !== nothing
                slopes[:,k] .= trip.line_slope
            end
        end
        diag_out[:line_slope] = slopes
    end

    # --- 3. Artificial viscosity: TITAN tensor stress qf, momentum force and compatible viscous heating ---
    # Port of TITAN `viscous` as in popiii-proto (julia/TitanResid.jl; heating in the compatible ECOMPAT form of
    # TitanResidFast.jl); see `av_stress`. qf[k] = stress of zone k; r3z[k] = r̄_k^{3μ/2} (μ = 2 spherical, 0 planar);
    # node work flux vnode(k, j) = cA r3z[k] u_j / r_j^{μ/2} (cA = 4π: TITAN's per-steradian rows × 4π).
    # Momentum force at node j: cA r_j^{-μ/2} (r3z[j] qf[j] - r3z[j-1] qf[j-1]); energy-row term of zone k: qf (vhi - vlo) (= -heating ≤ 0, see av_stress)
    # is minus the exact discrete work of that force (summation by parts): Σ_j u_j F_j + Σ_k term_k = boundary power (EnergyLedger).
    qf_av   = rws.qf_av
    av_act  = (T === Float64 && AV_ACTIVE_LOG[] !== nothing) ? Vector{Bool}(undef, nz) : nothing
    av_frz  = (T === Float64) ? AV_FREEZE[] : nothing
    r3z     = rws.r3z
    av_heat = rws.av_heat
    cA_av   = sph ? 4.0 * π : 1.0
    outer_has_row = bc.outer_kind in (:free, :constant_p)
    dmdt   = rws.dmdt
    e_face = rws.e_face
    Fθ      = rws.Fθ
    chi_m   = rws.chi_m
    kap_P   = rws.kap_P
    kap_E   = rws.kap_E
    emiss   = rws.emiss
    sig_s_m = rws.sig_s_m
    fill!(sig_s_m, zero(T))
    lcond   = true
    lcond && load_stellar_table()    # warm default table lock-free before threaded zone loop
    kcond   = rws.kcond              # Cassisi (2007) electron-conduction opacity [cm² g⁻¹]
    X_z     = rws.X_z
    Y_z     = rws.Y_z
    is_lag_mode = cfg.mesh.mode == :lagrangian

    if nw > 1
        _resid_pre_rad_pfor!(rws, old, cfg, av_act, av_frz, θ, cA_av, outer_has_row,
                             nz, ng, sph, lrad, lcond, is_lag_mode, nw)
    else
        _resid_pre_rad_range!(rws, old, cfg, av_act, av_frz, θ, cA_av, outer_has_row,
                              nz, ng, sph, lrad, lcond, is_lag_mode, 1, nz, 1, nb)
    end
    av_act !== nothing && push!(AV_ACTIVE_LOG[], av_act)
    dmdt[1]   = zero(T)
    e_face[1] = eθ[1]
    if bc.outer_kind == :inflow
        rho_in = bc.rho_outer
        Y_out  = bc.Y_outer !== nothing ? bc.Y_outer : (lnuc ? view(old.Y_nuc, :, nz) : (has_nuc ? view(st.Y_nuc, :, nz) : nothing))
        x_out  = bc.x_outer !== nothing ? bc.x_outer : (lchem ? view(old.x_chem, :, nz) : nothing)
        _, e_in, _ = eval_eos(rho_in, bc.T_outer, cfg; Y_nuc = Y_out, x_chem = x_out, lte_tab)
        v_out = ur[nb]
        if value(v_out) < 0.0
            dmdt[nb]   = Aθ[nb] * v_out * rho_in
            e_face[nb] = T(e_in)
        else
            dmdt[nb]   = Aθ[nb] * v_out * dθ[nz]
            e_face[nb] = eθ[nz]
        end
    else
        dmdt[nb]   = zero(T)
        e_face[nb] = eθ[nz]
    end

    dm_z    = rws.dm_z
    u_z     = rws.u_z
    f_edd   = rws.f_edd
    h_edd   = rws.h_edd
    avchi   = rws.avchi
    chi_mom = rws.chi_mom
    g_out   = rws.g_out
    E_cmb   = Vector{Float64}(undef, ng)
    bath_dipole = zeros(ng)
    E_in_rad = Vector{Float64}(undef, ng)
    F_in_rad = zeros(Float64, ng)
    use_m1_uv = lrad && (cfg.radiation.closure === :m1) && sph &&
                (cfg.radiation.flux_tie_hi > 0.0) && (ng >= 2) &&
                !isempty(cfg.radiation.edges_ev) && (cfg.radiation.edges_ev[end] >= 13.5)
    w_uv_f     = rws.w_uv_f
    h_cone_c_f = rws.h_cone_c_f
    if use_m1_uv
        fill!(w_uv_f, zero(T))
        fill!(h_cone_c_f, one(T))
    end

    dx_dt    = rws.dx_dt
    Λ_line   = rws.Λ_line
    nH_z     = rws.nH_z
    fill!(Λ_line, zero(T))
    fill!(nH_z, zero(T))
    g_ir = if lchem
        _eval_chem_rad_block!(dx_dt, Λ_line, nH_z, N_H2_col, chi_m, kap_P, kap_E, emiss, sig_s_m, rws.mol_ir, X_z, Y_z,
                              rθ, dθ, Tθ, Eθ, xθ, cfg, ng, ns, lrad;
                              Yθ = has_nuc ? Yθ : nothing,
                              analytic_h2 = old.lines === nothing && !(st.nh2lev > 0 && cfg.microphysics.include_h2_ali), freeze_nonlocal,
                              cr_trips_in = reuse_cr ? (ng <= CR_SUMMARY_MAXG ? rws.cr_trips : rws.cr_trips_full) : nothing,
                              N_col_H = N_col_H_θ_vec, N_col_He1 = N_col_He1_θ_vec, N_col_He2 = N_col_He2_θ_vec,
                              lcache, diag_out)
    else
        0
    end

    if diag_out !== nothing && st.nh2lev > 0 && cfg.microphysics.include_h2_ali
        # Use exactly the same time centering and chemistry as the thermal rows.
        for (key,data) in ((:h2_r,rθ),(:h2_u,uθ),(:h2_rho,dθ),(:h2_T,Tθ),
                           (:h2_x,xθ),(:h2_Y,Yθ),(:h2_volume,dVθ))
            _sink!(diag_out,key,data)
        end
    end
    cfg.solver.compensated_atomic_lines && _correct_atomic_lines!(rws,old,θ)
    line_loss = if old.lines !== nothing
        lchem && lrad && sph && cfg.microphysics.kinetics === :primordial_coupled ||
            throw(ArgumentError("H₂ line field requires coupled spherical radiation chemistry"))
        _line_losses(old.lines,cfg,dθ,Tθ,xθ,Yθ)
    end
    line_loss === nothing || _sink!(diag_out,:h2_loss,line_loss)

    # Single-pass implicit nuclear rates (feeds BOTH Y_nuc Newton rows AND src_nuc in gas energy row!)
    Ydot_z  = rws.Ydot_z
    eps_n_z = rws.eps_n_z
    fill!(eps_n_z, zero(T))
    proc_z  = diag_out === nothing ? nothing : zeros(Float64, 9, nz)   # sink: ε_nuc by process (NucNet `proc_out`)
    if lnuc
        _resid_nuc_pfor!(rws, cfg, lcache, proc_z, nz, ny)
        _sink!(diag_out, :eps_nuc, eps_n_z); _sink!(diag_out, :eps_proc, proc_z)
    end

    if lrad
        T_cmb = bc.T_rad_outer >= 0.0 ? bc.T_rad_outer : cfg.radiation.t_cmb
        b_cmb = Vector{Float64}(undef, ng)
        planck_group_fracs!(b_cmb, max(T_cmb, 1e-30), ng, cfg.radiation.edges_ev)
        b_in = Vector{Float64}(undef, ng)
        planck_group_fracs!(b_in, max(bc.T_rad_inner, 1e-30), ng, cfg.radiation.edges_ev)
        # Transparent incident blackbody experiment. Its apparent temperature
        # in the gas frame is T(1 - μ u/c), to first order. Integrating the
        # dipole over a fixed group gives -u T (dE_g/dT)/3. Use absolute
        # gas velocity, even when the grid moves. The VEF sweep already
        # treats the isotropic monopole as a separate term.
        if bc.rad_outer === :cmb && T_cmb > 0
            planck_dB_group_fracs!(bath_dipole,T_cmb,ng,cfg.radiation.edges_ev)
            bath_dipole .*= (4/3)*A_RAD*T_cmb^4
        end
        fill!(F_in_rad, 0.0)
        A1_in = face_area(value(rθ[1]), sph)
        for g in 1:ng
            E_cmb[g] = T_cmb > 0.0 ? A_RAD * T_cmb^4 * b_cmb[g] : 0.0
            if bc.rad_inner == :flux && bc.L_rad_inner > 0.0 && A1_in > 0.0
                F_in_rad[g] = (bc.L_rad_inner / A1_in) * b_in[g]
                E_in_rad[g] = 4.0 * F_in_rad[g] / C_LIGHT
            else
                E_in_rad[g] = bc.T_rad_inner > 0.0 ? A_RAD * bc.T_rad_inner^4 * b_in[g] : 0.0
            end
        end

        if !(lchem && cfg.microphysics.opacity == :multigroup_primordial)
            b_g = Vector{T}(undef, ng)
            @inbounds for k in 1:nz
                planck_group_fracs!(b_g, Tθ[k], ng, cfg.radiation.edges_ev)
                Yk = view(Yθ, :, k)
                χk, κPk, κEk = eval_opacity(dθ[k], Tθ[k], cfg; Y_nuc = Yk)
                Btot4pi = 4.0 * SIGMA_SB * Tθ[k]^4
                σsk = χk - κPk
                for g in 1:ng
                    chi_m[g, k]   = χk
                    kap_P[g, k]   = κPk
                    kap_E[g, k]   = κEk
                    emiss[g, k]   = κPk * b_g[g] * Btot4pi
                    sig_s_m[g, k] = pval(σsk) > 0.0 ? σsk : zero(σsk)
                end
            end
        end

        if cfg.radiation.closure === :m1
            m1_eddfac!(f_edd, h_edd, g_out, Eθ, Fθ, rθ, Aθ, dVθ, E_cmb,
                       sph, bc.rad_inner == :reflect || cfg.mesh.regular_centre, bc.rad_outer == :cmb)
        elseif freeze_nonlocal
            r_f = Float64[value(rθ[j]) for j in 1:nb]
            chi_vf_m = Matrix{Float64}(undef, nz, ng)
            sf_gf_m  = Matrix{Float64}(undef, nz, ng)
            @inbounds for g in 1:ng, k in 1:nz
                mol = g == g_ir ? map(value, rws.mol_ir[k]) : nothing
                chi_vf_m[k, g], sf_gf_m[k, g] = _angular_coefficients(
                    value(dθ[k]), value(Tθ[k]), value(Eθ[g, k]), value(chi_m[g, k]),
                    value(kap_P[g, k]), value(emiss[g, k]), value(sig_s_m[g, k]), mol)
            end
            vkey = (r_f, chi_vf_m, sf_gf_m, copy(E_cmb), copy(E_in_rad),
                    bc.rad_inner == :reflect, bc.rad_outer == :reflect, sph)
            f_ef, h_ef, g_of = if lcache !== nothing && lcache.vef_key !== nothing &&
                                  (lcache.vef_key::typeof(vkey)) == vkey && lcache.vef_val !== nothing
                lcache.vef_val::Tuple{Matrix{Float64},Matrix{Float64},Vector{Float64}}
            else
                f_new = Matrix{Float64}(undef, ng, nz)
                h_new = Matrix{Float64}(undef, ng, nb)
                g_new = Vector{Float64}(undef, ng)
                _resid_vef_frozen_pfor!(f_new, h_new, g_new, r_f, chi_vf_m, sf_gf_m, E_cmb, E_in_rad,
                                        bc.rad_inner == :reflect, bc.rad_outer == :reflect, sph, nz, nb, ng)
                if lcache !== nothing && all(isfinite, f_new) && all(isfinite, h_new) && all(isfinite, g_new)
                    lcache.vef_key = vkey
                    lcache.vef_val = (f_new, h_new, g_new)
                end
                (f_new, h_new, g_new)
            end
            @inbounds for g in 1:ng
                g_out[g] = T(g_of[g])
                for k in 1:nz; f_edd[g, k] = T(f_ef[g, k]); end
                for j in 1:nb; h_edd[g, j] = T(h_ef[g, j]); end
            end
        else
            _resid_vef_active_pfor!(rws, E_cmb, E_in_rad, g_ir,
                                    bc.rad_inner == :reflect, bc.rad_outer == :reflect, sph, nz, nb, ng)
        end
        if use_m1_uv
            g_cont = 1
            for gc in 2:(ng - 1)
                cfg.radiation.edges_ev[gc] <= 12.0 && (g_cont = gc)
            end
            closed_inner = bc.rad_inner == :reflect || cfg.mesh.regular_centre
            if freeze_nonlocal
                tau_cin_f = rws.tau_cin_f_buf
                tau_cin_f[nb] = 0.0
                @inbounds for k in nz:-1:1
                    tau_cin_f[k] = tau_cin_f[k + 1] + value(dθ[k]) * value(chi_m[g_cont, k]) * (value(rθ[k + 1]) - value(rθ[k]))
                end
                tau0_cf  = 0.0
                rsrc2_cf = closed_inner ? 0.0 : (value(rθ[1]) * value(rθ[1]))
                h_cone_c_f[1] = T(1.0)
                @inbounds for j in 2:nb
                    dtau_km  = value(dθ[j - 1]) * value(chi_m[g_cont, j - 1]) * (value(rθ[j]) - value(rθ[j - 1]))
                    ak_m     = exp(-dtau_km)
                    tau0_cf += dtau_km
                    rsrc2_cf = ak_m * rsrc2_cf + (1.0 - ak_m) * (value(rθ[j]) * value(rθ[j]))
                    h_cone_c_f[j] = T(_cone_h_from_rsrc2(rsrc2_cf, value(rθ[j])))
                    if j <= nz
                        wc_out = closed_inner ? smooth_ramp(tau0_cf, 2.0, 10.0) : 1.0
                        w_uv_f[j] = T(wc_out * flux_tie_weight(tau_cin_f[j], 1.5, 5.0))
                    end
                end
            else
                tau_cin = rws.tau_cin_buf
                tau_cin[nb] = zero(T)
                @inbounds for k in nz:-1:1
                    tau_cin[k] = tau_cin[k + 1] + dθ[k] * chi_m[g_cont, k] * (rθ[k + 1] - rθ[k])
                end
                tau0_c  = zero(T)
                rsrc2_c = closed_inner ? zero(T) : (rθ[1] * rθ[1])
                h_cone_c_f[1] = one(T)
                @inbounds for j in 2:nb
                    dtau_km  = dθ[j - 1] * chi_m[g_cont, j - 1] * (rθ[j] - rθ[j - 1])
                    ak_m     = exp(-dtau_km)
                    tau0_c  += dtau_km
                    rsrc2_c  = ak_m * rsrc2_c + (one(T) - ak_m) * (rθ[j] * rθ[j])
                    h_cone_c_f[j] = _cone_h_from_rsrc2(rsrc2_c, rθ[j])
                    if j <= nz
                        wc_out = closed_inner ? smooth_ramp(tau0_c, 2.0, 10.0) : one(T)
                        w_uv_f[j] = wc_out * flux_tie_weight(tau_cin[j], 1.5, 5.0)
                    end
                end
            end
        end
    end

    if nw > 1
        _resid_uz_avchi_pfor!(rws, cfg, nz, ng, lrad, use_m1_uv, nw)
    else
        _resid_uz_avchi_range!(rws, cfg, nz, ng, lrad, use_m1_uv, 1, nz, 1, nb)
    end

    ir_power = if old.ir !== nothing
        bc.rad_inner == :reflect && bc.rad_outer == :cmb && E_cmb[1]>0 &&
            u_grid_prescribed === nothing || throw(ArgumentError("Transient IR needs a fixed sphere and incident bath"))
        ir_edge = bath_dipole[1] - (4/3)*E_cmb[1]
        _ir_sweep!(rws,old.ir,bc,E_cmb[1],dt,θ,g_ir==1,freeze_nonlocal,diag_out,ir_edge,cfg)
    end

    if lrad
        _sink!(diag_out, :chi_m, chi_m); _sink!(diag_out, :kap_P, kap_P); _sink!(diag_out, :kap_E, kap_E)
        _sink!(diag_out, :sig_s, sig_s_m); _sink!(diag_out, :f_edd, f_edd); _sink!(diag_out, :h_edd, h_edd)
        _sink!(diag_out, :g_out, g_out); _sink!(diag_out, :emiss, emiss)
    end
    _sink!(diag_out, :kcond, kcond)

    # --- 5b. TDC Convection (LinearResponse in :primordial_coupled + implicit diffusivity D_if) ---
    F_conv = rws.F_conv; fill!(F_conv, zero(T))
    Q_gas  = rws.Q_gas;  fill!(Q_gas,  zero(T))
    R_tdc  = rws.R_tdc;  fill!(R_tdc,  zero(T))
    D_if   = rws.D_if;   fill!(D_if,   zero(T))
    if ltdc
        nuc_pre_θ = nuc_pre_in !== nothing ? nuc_pre_in[2] : nothing
        _eval_tdc_block!(F_conv, Q_gas, R_tdc, D_if,
                         rθ, rcθ, Azθ, Aθ, mθ, uθ, dθ, Tθ, eθ,
                         dmn, old.dm, dmθ, dmdt, wn, wθ, old.w, Ptθ,
                         chi_m, kcond, lcond, pθ, f_edd, Eθ, xθ, Yθ, N_H2_col,
                         st, cfg, lte_tab, tdc_par, dt, ng, ns, lnuc ? ny : 0,
                         sph, lrad, lchem, has_nuc, bc.ext_halo;
                         nuc_pre_θ = nuc_pre_θ, lcache = lcache, freeze_nonlocal, lresp_mode,
                         N_out_H = rws.N_out_H_θ, N_out_He1 = rws.N_out_He1_θ, N_out_He2 = rws.N_out_He2_θ,
                         F_out = tdc_F_out, diag_out, rws)
        _sink!(diag_out, :F_conv, F_conv); _sink!(diag_out, :Q_gas, Q_gas); _sink!(diag_out, :D_if, D_if)
    elseif diag_out !== nothing
        # Populate `:kapR` diagnostic sink even when `convection.enabled = false` so ExplorerFrame optical-depth/photosphere fields work
        kapR_diag = fill(NaN, nz)
        if lrad
            if ng == 1
                @inbounds for k in 1:nz; kapR_diag[k] = Float64(pval(chi_m[1, k])); end
            else
                w_ross_d = Vector{Float64}(undef, ng)
                @inbounds for k in 1:nz
                    planck_dB_group_fracs!(w_ross_d, Float64(pval(Tθ[k])), ng, cfg.radiation.edges_ev)
                    inv_kR = 0.0; w_sum = 0.0
                    for g in 1:ng
                        inv_kR += w_ross_d[g] / Float64(pval(chi_m[g, k]))
                        w_sum  += w_ross_d[g]
                    end
                    kapR_diag[k] = w_sum / inv_kR
                end
            end
        else
            @inbounds for k in 1:nz
                Yk = lnuc ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
                χk, _, _ = eval_opacity(dθ[k], Tθ[k], cfg; Y_nuc = Yk)
                kapR_diag[k] = Float64(pval(χk))
            end
        end
        _sink!(diag_out, :kapR, kapR_diag)
    end

    # Precompute interface turbulent mixing conductance C_mix[j] = A_j * ρ_j * D_if[j] / Δr_c [g s⁻¹]
    if nw > 1 && diag_out === nothing && old.ir === nothing
        if cfg.hydro.compatible_gravity_work
            bc.outer_kind in (:wall, :inflow) && bc.inner_kind == :wall ||
                error("Compatible gravity work requires a closed centre and a wall or inflow exterior")
        end
        return _resid_assemble_rows_pfor!(R, δ, rws, st, old, sc, cfg, bc, L, u_grid_prescribed,
                                          E_cmb, E_in_rad, F_in_rad, bath_dipole, line_loss, dt, θ, cA_av,
                                          nz, ng, ns, ny, neqn, sph, lrad, lchem, lnuc, has_nuc,
                                          ltdc, lcond, freeze_nonlocal, use_m1_uv, nw)
    end
    return _resid_assemble_rows_serial!(R, δ, rws, st, old, sc, cfg, bc, L, u_grid_prescribed,
                                        E_cmb, E_in_rad, F_in_rad, bath_dipole, line_loss, ir_power,
                                        dt, θ, cA_av, nz, ng, ns, ny, neqn, sph, lrad, lchem, lnuc, has_nuc,
                                        ltdc, lcond, freeze_nonlocal, use_m1_uv, diag_out)
end

@noinline function _resid_assemble_rows_serial!(R::AbstractVector{T}, δ::AbstractVector{T}, rws::_ResidWS{T},
                                                st::SimState, old::OldStageData, sc::NewtonScales,
                                                cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                                                u_grid_prescribed::Union{Nothing,Vector{Float64}},
                                                E_cmb::Vector{Float64}, E_in_rad::Vector{Float64}, F_in_rad::Vector{Float64}, bath_dipole::Vector{Float64},
                                                line_loss, ir_power, dt::Float64, θ::Float64, cA_av::Float64,
                                                nz::Int, ng::Int, ns::Int, ny::Int, neqn::Int,
                                                sph::Bool, lrad::Bool, lchem::Bool, lnuc::Bool, has_nuc::Bool,
                                                ltdc::Bool, lcond::Bool, freeze_nonlocal::Bool, use_m1_uv::Bool,
                                                diag_out::Union{Nothing,AbstractDict{Symbol,Any}}) where {T<:Real}
    nb = nz + 1
    rn = rws.rn; mn = rws.mn; un = rws.un; dn = rws.dn; en = rws.en
    En = rws.En; Fn = rws.Fn; xn = rws.xn; Yn = rws.Yn
    rθ = rws.rθ; rcθ = rws.rcθ; uθ = rws.uθ; mθ = rws.mθ; ur = rws.ur
    Aθ = rws.Aθ; dVn = rws.dVn; dVθ = rws.dVθ; dmn = rws.dmn; dmθ = rws.dmθ
    dθ = rws.dθ; Tθ = rws.Tθ; pθ = rws.pθ; eθ = rws.eθ; Ptθ = rws.Ptθ
    Eθ = rws.Eθ; Fθ = rws.Fθ; xθ = rws.xθ; Yθ = rws.Yθ
    qf_av = rws.qf_av; r3z = rws.r3z; av_heat = rws.av_heat; dmdt = rws.dmdt; e_face = rws.e_face; dm_z = rws.dm_z; u_z = rws.u_z
    chi_m = rws.chi_m; kap_E = rws.kap_E; f_edd = rws.f_edd; h_edd = rws.h_edd
    avchi = rws.avchi; chi_mom = rws.chi_mom; g_out = rws.g_out; kcond = rws.kcond
    Λ_line = rws.Λ_line; dx_dt = rws.dx_dt; Ydot_z = rws.Ydot_z; eps_n_z = rws.eps_n_z
    F_conv = rws.F_conv; Q_gas = rws.Q_gas; D_if = rws.D_if; R_tdc = rws.R_tdc
    w_uv_f = rws.w_uv_f; h_cone_c_f = rws.h_cone_c_f

    C_mix = rws.C_mix; fill!(C_mix, zero(T))
    if ltdc && (lchem || lnuc)
        @inbounds for j in 2:nz
            rho_j    = 0.5 * (dθ[j - 1] + dθ[j])
            C_mix[j] = Aθ[j] * rho_j * D_if[j] / (rcθ[j] - rcθ[j - 1])
        end
    end

    # --- 6. Assemble Residual Rows ---
    fill!(R, zero(T))

    # 6a. GRID EQUATION (IR) for j = 1..nb
    @inbounds for j in 1:nb
        off = (j - 1) * neqn
        if fixed_radius(cfg, bc, j, nb)
            R[off + L.ir] = rn[j] - old.r[j]
        elseif (j == 1 && bc.inner_kind == :piston) || cfg.mesh.mode == :lagrangian
            R[off + L.ir] = (rn[j] - old.r[j]) / dt - uθ[j]
        elseif cfg.mesh.mode in (:prescribed, :adaptive)
            vg = u_grid_prescribed === nothing ? 0.0 : u_grid_prescribed[j]
            R[off + L.ir] = (rn[j] - old.r[j]) / dt - vg
        else
            R[off + L.ir] = rn[j] - old.r[j]
        end
    end

    # 6b. MASS EQUATION (IM) for j = 1..nb
    @inbounds begin
        R[L.im] = mn[1] - cfg.mesh.inner_mass
        for j in 2:nb
            off = (j - 1) * neqn
            R[off + L.im] = mn[j] - mn[j - 1] - dmn[j - 1]
        end
    end

    # 6c. CONTINUITY EQUATION (ID) for k = 1..nz (and identity at nb)
    @inbounds for k in 1:nz
        off = (k - 1) * neqn
        R[off + L.id] = _mass_storage(dn[k],dVn[k],old.gas[k],rws.rho_lo[k]) / dt + dmdt[k + 1] - dmdt[k]
    end
    R[(nb - 1) * neqn + L.id] = δ[(nb - 1) * neqn + L.id]

    # 6d. GAS MOMENTUM EQUATION (IU) for j = 1..nb
    # Outward positive. Index k denotes the outer face of zone k. Leave the
    # last face missing since it has a separate boundary equation.
    forces = diag_out === nothing ? nothing : (
        gravity=fill(NaN,nz), pressure=fill(NaN,nz), radiation=fill(NaN,nz),
        viscosity=fill(NaN,nz), advection=fill(NaN,nz), net=fill(NaN,nz), mass_term=fill(NaN,nz))
    @inbounds R[L.iu] = un[1] - inner_velocity(cfg, bc)
    @inbounds for j in 2:nz
        off  = (j - 1) * neqn
        Mj_n = 0.5 * (dmn[j - 1] + dmn[j])
        Mj_o = 0.5 * (old.dm[j - 1] + old.dm[j])
        Mj_θ = 0.5 * (dmθ[j - 1] + dmθ[j])

        rho_f = 0.5 * (dθ[j - 1] + dθ[j])
        P_tot = 0.5 * (pθ[j - 1] + Ptθ[j - 1] + pθ[j] + Ptθ[j])
        e_tot = 0.5 * (eθ[j - 1] + eθ[j])
        if lrad
            P_rad_m, E_rad_m = _radiation_moments(f_edd, Eθ, j-1)
            P_rad_p, E_rad_p = _radiation_moments(f_edd, Eθ, j)
            P_tot += 0.5 * (P_rad_m + P_rad_p)
            e_tot += 0.5 * (E_rad_m / dθ[j - 1] + E_rad_p / dθ[j])
        end
        m_gj = bc.ext_halo === nothing ? mθ[j] : (mθ[j] + halo_mass(bc.ext_halo, rθ[j]))
        g_j = grav_accel(rθ[j], m_gj, rho_f, P_tot, e_tot, cfg.hydro.gravity, sph)

        rad_frc = zero(T)
        if lrad
            for g in 1:ng
                rad_frc += chi_mom[g, j] * Fθ[g, j] / C_LIGHT
            end
        end

        p_eff_lo = pθ[j - 1] + Ptθ[j - 1]
        p_eff_hi = pθ[j]     + Ptθ[j]
        av_frc   = (sph ? cA_av / rθ[j] : one(T)) * (r3z[j] * qf_av[j] - r3z[j - 1] * qf_av[j - 1])

        w_mom = if cfg.hydro.hydrostatic
            Aθ[j] * (p_eff_hi - p_eff_lo) + g_j * Mj_θ - rad_frc * Mj_θ
        else
            (Mj_n * un[j] - Mj_o * old.u[j]) / dt +
            (dm_z[j] * u_z[j] - dm_z[j - 1] * u_z[j - 1]) +
            Aθ[j] * (p_eff_hi - p_eff_lo) +
            av_frc +
            g_j * Mj_θ -
            rad_frc * Mj_θ
        end
        if forces !== nothing
            forces.gravity[j-1] = -value(g_j)
            forces.pressure[j-1] = value(Aθ[j] * (p_eff_lo - p_eff_hi) / Mj_θ)
            forces.radiation[j-1] = value(rad_frc)
            if !cfg.hydro.hydrostatic
                forces.viscosity[j-1] = -value(av_frc / Mj_θ)
                forces.advection[j-1] = value((dm_z[j-1]*u_z[j-1] - dm_z[j]*u_z[j]) / Mj_θ)
                # At a fixed face the dual mass changes by the difference
                # of the two adjacent zone-centred mass fluxes.
                if cfg.mesh.mode == :eulerian
                    forces.mass_term[j-1] = value(-uθ[j] * (dm_z[j-1]-dm_z[j]) / Mj_θ)
                end
            end
            # At the diagnostic state (zero increment) the time term is zero.
            # Retain the assembled sum before rounding components to Float32.
            forces.net[j-1] = -value(w_mom / Mj_θ)
        end
        if cfg.hydro.hydrostatic
            R[off + L.ir] = w_mom
            R[off + L.iu] = (rn[j] - old.r[j]) / dt - uθ[j]
        else
            R[off + L.iu] = w_mom
        end
    end
    forces === nothing || (diag_out[:momentum] = forces)
    @inbounds begin
        off_b = (nb - 1) * neqn
        prescribed_u = outer_velocity(bc)
        if prescribed_u !== nothing
            R[off_b + L.iu] = un[nb] - prescribed_u
        else
            Mb_n = 0.5 * dmn[nz]
            Mb_o = 0.5 * old.dm[nz]
            Mb_θ = 0.5 * dmθ[nz]
            m_gb = bc.ext_halo === nothing ? mθ[nb] : (mθ[nb] + halo_mass(bc.ext_halo, rθ[nb]))
            g_b  = grav_accel(rθ[nb], m_gb, dθ[nz], pθ[nz] + Ptθ[nz], eθ[nz], cfg.hydro.gravity, sph)
            rad_frc = zero(T)
            if lrad
                for g in 1:ng
                    rad_frc += chi_mom[g, nb] * Fθ[g, nb] / C_LIGHT
                end
            end
            av_b = -(sph ? cA_av / rθ[nb] : one(T)) * r3z[nz] * qf_av[nz]
            w_b = if cfg.hydro.hydrostatic
                Aθ[nb] * (bc.p_outer - (pθ[nz] + Ptθ[nz])) + g_b * Mb_θ - rad_frc * Mb_θ
            else
                (Mb_n * un[nb] - Mb_o * old.u[nb]) / dt -
                dm_z[nz] * u_z[nz] +
                Aθ[nb] * (bc.p_outer - (pθ[nz] + Ptθ[nz])) +
                av_b +
                g_b * Mb_θ -
                rad_frc * Mb_θ
            end
            if cfg.hydro.hydrostatic
                R[off_b + L.ir] = w_b
                R[off_b + L.iu] = (rn[nb] - old.r[nb]) / dt - uθ[nb]
            else
                R[off_b + L.iu] = w_b
            end
        end
    end

    # 6e-0. Electron-conduction heat flux F_cond[j] = -K ∇T at interior interfaces (K = 16σT³/(3ρκ_cond), Cassisi et al.
    # 2007), exact series resistance of the two half zones (mass-weighted arithmetic κ_cond; the radiative diffusion potential T⁴).
    # F_cond[1] = F_cond[nb] = 0: no conductive flux through the centre (symmetry) or the outer face (the gas-energy row has
    # no outer-boundary heat flux, as for F_conv; the surface energy loss is the radiative Marshak flux), so the
    # divergence telescopes and the total-energy ledger needs no boundary term.
    F_cond = rws.F_cond; fill!(F_cond, zero(T))
    if lcond
        @inbounds for j in 2:nz
            F_cond[j] = electron_conduction_flux(Tθ[j - 1], Tθ[j], kcond[j - 1], kcond[j],
                                                 dmθ[j - 1], dmθ[j], Aθ[j])
        end
    end

    _sink!(diag_out, :F_cond, F_cond)

    # 6e. COMPATIBLE INTERNAL-ENERGY GAS ROW (IT) for k = 1..nz
    @inbounds for k in 1:nz
        off  = (k - 1) * neqn
        mn_k = dmn[k]
        mo_k = old.dm[k]

        c_lo = (k > 1) ? 1.0 : 0.0
        c_hi = (k < nz || bc.outer_kind in (:free, :constant_p)) ? 1.0 : 0.0
        du2_active = c_lo * (un[k] - old.u[k])^2 + c_hi * (un[k + 1] - old.u[k + 1])^2

        e_kin_t = cfg.hydro.hydrostatic ? zero(T) :
            (-(2.0 * θ - 1.0) * 0.125 * (mn_k + mo_k) +
             (θ^2 - θ + 0.5) * 0.25 * (mn_k - mo_k)) * du2_active / dt

        e_kin_adv = if cfg.hydro.hydrostatic || cfg.mesh.mode == :lagrangian
            zero(T)
        else
            -dm_z[k] * (uθ[k + 1] - uθ[k]) * (0.5 * (uθ[k] + uθ[k + 1]) - u_z[k]) + _kinetic_divergence(dmdt,uθ,k,nz)
        end

        # In optically thick LTE zones (`sc.rad_therm[k] == true`), row `L.it` represents total
        # matter + radiation thermal energy `R_gas + ∑_g R_{E_g}`, cancelling `-rad_xch + ∑_g xch_g ≡ 0`
        # analytically before Float64 addition so `Δm c_V T / dt` retains full 53-bit mantissa precision
        # even when `|∂rad_xch/∂T| / (Δm c_V T / dt) > 10¹⁶` on KH / nuclear evolution timescales.
        use_rad_therm = lrad && k <= length(sc.rad_therm) && sc.rad_therm[k]
        rad_xch = zero(T)
        if lrad
            if !use_rad_therm
                m1_pos_xch = cfg.radiation.closure === :m1
                for g in 1:ng
                    rad_xch += _group_exchange(rws,old,g,k,θ,cfg.radiation.compensated_exchange,m1_pos_xch) * dmθ[k] -
                               Λ_line[g, k] * dVθ[k]
                end
            end
        elseif lchem
            rad_xch -= Λ_line[1, k] * dVθ[k]
        end

        src_nuc = lnuc ? (eps_n_z[k] * dmθ[k]) : zero(T)
        src_nu  = zero(T)
        if cfg.microphysics.include_neutrinos
            Yk = lnuc ? view(Yθ, :, k) : (has_nuc ? view(st.Y_nuc, :, k) : nothing)
            Ye_k, z2y_k, _, _ = comp_moments(cfg, Yk)
            src_nu = eps_nu(dθ[k], Tθ[k], Ye_k, z2y_k) * dmθ[k]
        end

        conv_div = ltdc ? (Aθ[k + 1] * F_conv[k + 1] - Aθ[k] * F_conv[k]) : zero(T)
        cond_div = lcond ? (Aθ[k + 1] * F_cond[k + 1] - Aθ[k] * F_cond[k]) : zero(T)
        turb_xch = ltdc ? Q_gas[k] : zero(T)

        R[off + L.it] = _internal_storage(dn[k],dVn[k],en[k],old.gas[k],rws.rho_lo[k]) / dt +
                        (dmdt[k + 1] * e_face[k + 1] - dmdt[k] * e_face[k]) +
                        pθ[k] * (Aθ[k + 1] * uθ[k + 1] - Aθ[k] * uθ[k]) + av_heat[k] +
                        e_kin_t + e_kin_adv + old.kstar[k] / dt +
                        conv_div + cond_div - turb_xch -
                        rad_xch - src_nuc + src_nu
        # The line loss leaves through a separate radiation boundary. It
        # survives summing gas and multigroup energy in thermalized rows.
        if line_loss !== nothing
            R[off + L.it] += line_loss[k] * dVθ[k]
        end
    end
    R[(nb - 1) * neqn + L.it] = δ[(nb - 1) * neqn + L.it]

    if cfg.hydro.compatible_gravity_work
        bc.outer_kind in (:wall,:inflow) && bc.inner_kind == :wall ||
            error("Compatible gravity work requires a closed centre and a wall or inflow exterior")
        add_gravity_work!(R,L,rθ,mθ,uθ,dmθ,dmdt,bc.ext_halo)
        # The flux work uses the gradient of binding energy at θ. For
        # quadratic Q the exact increment exceeds that linearization by
        # (1-2θ)Q(new-old). At θ=1 the old state can be the BDF2 history,
        # whose own quadratic correction is already included in kstar.
        if θ != 0.5
            for k in 1:nz
                dm = _mass_storage(dn[k],dVn[k],old.gas[k],rws.rho_lo[k])
                q = binding_quadratic(k,rθ,mn,old.m,dm)
                R[(k-1)*neqn+L.it] += (1-2θ)*q/dt
            end
        end
    end

    # 6f. MULTIGROUP LAB-FRAME RADIATION ENERGY & MOMENTUM ROWS (g = 1..ng)
    if lrad
        Eg_row  = rws.row_z
        E_adv_f = rws.row_f1
        work_f  = rws.row_f2
        pressure_erg_s = zero(T)
        for g in 1:ng
            ie = idx_E(L, g)
            iF = idx_F(L, g)
            # The first-order lab flux of the incident bath in fixed bins
            # is u*T*dE_g/dT / 3. The advection and pressure-work terms
            # already supply 4*u*E_g / 3. Their difference is a bin-edge
            # flux, which telescopes over all groups. Only this prescribed
            # bath has a known spectrum. No assumption about stellar light.
            edge = bc.rad_outer === :cmb ? bath_dipole[g] - (4/3)*E_cmb[g] : 0.0
            @inbounds for k in 1:nz
                Eg_row[k] = Eθ[g, k]
            end
            E_adv_f[1] = zero(T)
            E_adv_f[nb] = bc.outer_kind == :inflow ? Aθ[nb] * ur[nb] * (value(ur[nb]) < 0.0 ? T(E_cmb[g]) : Eθ[g, nz]) : zero(T)

            # One power per face, with opposite signs in adjacent shells.
            work_f[1] = Aθ[1] * uθ[1] * (f_edd[g,1] * Eθ[g,1])
            work_f[nb] = Aθ[nb] * uθ[nb] * (f_edd[g,nz] * Eθ[g,nz])
            if diag_out !== nothing
                pressure_erg_s += work_f[nb] - work_f[1]
            end
            use_m1_cone = (cfg.radiation.closure === :m1) && sph
            is_ion_uv   = use_m1_uv && g >= 2 && cfg.radiation.edges_ev[g - 1] >= 13.5
            tau0_m1_f  = 0.0
            rsrc2_m1_f = 0.0
            tau0_m1    = zero(T)
            rsrc2_m1   = zero(T)
            if use_m1_cone
                if freeze_nonlocal
                    tau0_m1_f  = value(dθ[1]) * value(chi_m[g, 1]) * (value(rθ[2]) - value(rθ[1]))
                    a1_f       = exp(-tau0_m1_f)
                    rsrc2_m1_f = (1.0 - a1_f) * (value(rθ[2]) * value(rθ[2]))
                else
                    tau0_m1  = dθ[1] * chi_m[g, 1] * (rθ[2] - rθ[1])
                    a1       = exp(-tau0_m1)
                    rsrc2_m1 = (one(T) - a1) * (rθ[2] * rθ[2])
                end
            end
            @inbounds for j in 2:nz
                off = (j - 1) * neqn
                Mj_n = 0.5 * (dmn[j - 1] + dmn[j])
                Mj_o = 0.5 * (old.dm[j - 1] + old.dm[j])
                Mj_θ = 0.5 * (dmθ[j - 1] + dmθ[j])
                rho_f_n = 0.5 * (dn[j - 1] + dn[j])
                rho_f_o = 0.5 * (old.rho[j - 1] + old.rho[j])

                qs = vefq(f_edd[g,j-1], f_edd[g,j], rθ[j-1], rθ[j], rθ[j+1], sph)
                left = f_edd[g,j-1] * Eθ[g,j-1] / qs
                right = qs * f_edd[g,j] * Eθ[g,j]
                R_mom_rad = ((Mj_n * Fn[g, j] / rho_f_n) - (Mj_o * old.F[g, j] / rho_f_o)) / (C_LIGHT * C_LIGHT * dt) +
                            Aθ[j] * (right - left) +
                            Mj_θ * avchi[g, j] * Fθ[g, j] / C_LIGHT

                tau0_j  = use_m1_cone ? (freeze_nonlocal ? T(tau0_m1_f)  : tau0_m1)  : zero(T)
                rsrc2_j = use_m1_cone ? (freeze_nonlocal ? T(rsrc2_m1_f) : rsrc2_m1) : zero(T)
                wt = if cfg.radiation.closure === :m1
                    wt_m1 = if use_m1_cone && value(tau0_j) > 0.5
                        dm_t   = dθ[j - 1] * chi_m[g, j - 1] * (rθ[j] - rθ[j - 1])
                        dp_t   = dθ[j]     * chi_m[g, j]     * (rθ[j + 1] - rθ[j])
                        w_core = smooth_ramp(tau0_j, 0.5, 3.0)
                        flux_tie_weight(0.5 * (dm_t + dp_t), cfg.radiation.flux_tie_lo, cfg.radiation.flux_tie_hi) * w_core
                    else
                        zero(T)
                    end
                    (is_ion_uv && value(w_uv_f[j]) > 0.0) ? (one(T) - (one(T) - wt_m1) * (one(T) - w_uv_f[j])) : wt_m1
                else
                    _face_tie(rws,g,j,cfg.radiation)
                end
                # A moving mesh can give advection and pressure work
                # different donors. Reuse the face state when they agree.
                Ew = _radiation_face_energy(Eg_row, rθ, rcθ, uθ[j], j, nz)
                if cfg.mesh.mode == :lagrangian
                    E_adv_f[j] = zero(T)
                else
                    same = (value(ur[j]) >= 0) == (value(uθ[j]) >= 0)
                    Ea = same ? Ew : _radiation_face_energy(Eg_row, rθ, rcθ, ur[j], j, nz)
                    E_adv_f[j] = Aθ[j] * ur[j] * Ea
                end
                work_f[j] = _face_work(rws,j,f_edd[g,j-1],f_edd[g,j],left,right,Ew,wt)
                if value(wt) > 0.0
                    # Both closures use the comoving first moment in opaque
                    # gas. A constant-source sweep across opaque cells gives
                    # an interface jump instead of the diffusion flux.
                    R_tie = if g==1 && ir_power !== nothing
                        # The thin transient constraint is on lab power.
                        lab = Aθ[j]*(Fθ[g,j]+uθ[j]*edge)+E_adv_f[j]+work_f[j]
                        lab/C_LIGHT-ir_power[j]
                    elseif cfg.radiation.closure === :m1
                        Ash_m  = dVθ[j - 1] / (rθ[j] - rθ[j - 1])
                        E_bg_g = bc.rad_outer === :cmb ? E_cmb[g] : 0.0
                        if is_ion_uv && value(w_uv_f[j]) > 0.0
                            h_m1    = _cone_h_from_rsrc2(rsrc2_j, rθ[j])
                            hc_j    = h_cone_c_f[j]
                            tau_am  = (kap_E[g, j - 1] * dmθ[j - 1]) / (hc_j * Ash_m)
                            fac_uv  = _bernoulli_atten(tau_am) * hc_j
                            fac_eff = value(w_uv_f[j]) >= 1.0 ? fac_uv : ((one(T) - w_uv_f[j]) * h_m1 + w_uv_f[j] * fac_uv)
                            target  = fac_eff * (Ash_m / Aθ[j]) * (Eθ[g, j - 1] - E_bg_g)
                        else
                            h_cone = _cone_h_from_rsrc2(rsrc2_j, rθ[j])
                            target = h_cone * (Ash_m / Aθ[j]) * (Eθ[g, j - 1] - E_bg_g)
                        end
                        Aθ[j] * ((Fθ[g, j] + uθ[j] * bath_dipole[g]) / C_LIGHT - target)
                    else
                        target = _thin_flux_over_c(h_edd[g,j], Eθ[g,j-1], Eθ[g,j])
                        Aθ[j] * ((Fθ[g,j] + uθ[j]*bath_dipole[g]) / C_LIGHT - target)
                    end
                    R[off + iF] = (1.0 - wt) * R_mom_rad + wt * R_tie
                else
                    R[off + iF] = R_mom_rad
                end
                if use_m1_cone
                    if freeze_nonlocal
                        dtau_jf    = value(dθ[j]) * value(chi_m[g, j]) * (value(rθ[j + 1]) - value(rθ[j]))
                        aj_f       = exp(-dtau_jf)
                        tau0_m1_f += dtau_jf
                        rsrc2_m1_f = aj_f * rsrc2_m1_f + (1.0 - aj_f) * (value(rθ[j + 1]) * value(rθ[j + 1]))
                    else
                        dtau_j   = dθ[j] * chi_m[g, j] * (rθ[j + 1] - rθ[j])
                        aj       = exp(-dtau_j)
                        tau0_m1 += dtau_j
                        rsrc2_m1 = aj * rsrc2_m1 + (one(T) - aj) * (rθ[j + 1] * rθ[j + 1])
                    end
                end
            end

            m1_pos_xch = cfg.radiation.closure === :m1
            @inbounds for k in 1:nz
                off = (k - 1) * neqn
                wk = work_f[k+1] - work_f[k]
                wk = _force_work(wk,k,nz,dmθ,uθ,chi_mom,Fθ,g,bc)

                xch_g = _group_exchange(rws,old,g,k,θ,cfg.radiation.compensated_exchange,m1_pos_xch) * dmθ[k] -
                        Λ_line[g, k] * dVθ[k]

                edge_div = edge * (Aθ[k+1]*uθ[k+1] - Aθ[k]*uθ[k])
                storage = g <= size(st.E_lo,1) ?
                    _ir_storage(En[g,k],rws.E_lo[g,k],dVn[k],old,k,g) :
                    En[g,k]*dVn[k] - old.E_vol[g,k]
                rad_tr_g = storage / dt +
                           (Aθ[k + 1] * Fθ[g, k + 1] - Aθ[k] * Fθ[g, k]) +
                           (E_adv_f[k + 1] - E_adv_f[k]) +
                           wk + edge_div

                R[off + ie] = rad_tr_g + xch_g
                if k <= length(sc.rad_therm) && sc.rad_therm[k]
                    R[off + L.it] += rad_tr_g
                end
            end
            R[(nb - 1) * neqn + ie] = δ[(nb - 1) * neqn + ie]

            if bc.rad_inner == :reflect || cfg.mesh.regular_centre
                R[iF] = Fn[g, 1]
            elseif bc.rad_inner == :flux
                R[iF] = Fn[g, 1] - F_in_rad[g]
            else
                R[iF] = Fn[g, 1] + 0.5 * C_LIGHT * (En[g, 1] - E_in_rad[g])
            end

            off_b = (nb - 1) * neqn
            if g==1 && ir_power !== nothing
                lab = Aθ[nb]*(Fθ[g,nb]+uθ[nb]*edge)+E_adv_f[nb]+work_f[nb]
                R[off_b+iF] = (lab-C_LIGHT*ir_power[nb])/Aθ[nb]
                if diag_out !== nothing && !freeze_nonlocal
                    _ir_history!(diag_out,old.ir,rws,edge,E_adv_f,work_f,C_LIGHT*θ*dt)
                end
            elseif bc.rad_outer == :reflect
                R[off_b + iF] = Fn[g, nb]
            elseif bc.rad_outer == :marshak
                R[off_b + iF] = Fn[g, nb] - 0.5 * C_LIGHT * (En[g, nz] - E_cmb[g])
            else
                out_flx = cfg.radiation.closure === :m1 ? (g_out[g] * (En[g,nz] - E_cmb[g])) :
                                                          _outer_flux_over_c(g_out[g], En[g,nz], E_cmb[g])
                R[off_b + iF] = Fn[g, nb] + un[nb]*bath_dipole[g] - C_LIGHT * out_flx
            end
        end
        if diag_out !== nothing
            diag_out[:rad_pressure_erg_s] = pressure_erg_s
        end
    end

    # 6g. COUPLED PRIMORDIAL CHEMICAL SPECIES CONTINUITY ROWS (advection + implicit mixing + kinetics)
    if lchem
        xs_row = rws.row_z
        xf_row = rws.row_f1
        fm_row = rws.row_f2
        for s in 1:ns
            ix = idx_x(L, s)
            @inbounds for k in 1:nz
                xs_row[k] = xθ[s, k]
            end
            xf_row[1] = xs_row[1]
            fm_row[1] = zero(T)
            @inbounds for j in 2:nz
                # The inward donor on a graded cloud grid can be wider than
                # its neighbour. Keep each transported fraction between the
                # two cell means even when one is almost fully molecular.
                xf_row[j] = cfg.mesh.mode == :lagrangian ? zero(T) : graded_face(xs_row, rθ, rcθ, ur[j], j, nz)
                fm_row[j] = ltdc ? (-C_mix[j] * (xs_row[j] - xs_row[j - 1])) : zero(T)
            end
            xf_row[nb] = (bc.outer_kind == :inflow && value(ur[nb]) < 0.0 && bc.x_outer !== nothing && s <= length(bc.x_outer)) ?
                         T(bc.x_outer[s]) : xs_row[nz]
            fm_row[nb] = zero(T)
            @inbounds for k in 1:nz
                off = (k - 1) * neqn
                R[off + ix] = (dmn[k] * xn[s, k] - old.dm[k] * old.x_chem[s, k]) / dt +
                              (dmdt[k + 1] * xf_row[k + 1] - dmdt[k] * xf_row[k]) +
                              (fm_row[k + 1] - fm_row[k]) -
                              dmθ[k] * dx_dt[s, k]
            end
            R[(nb - 1) * neqn + ix] = δ[(nb - 1) * neqn + ix]
        end
    end

    # 6g-nuc. COUPLED NUCLEAR ISOTOPE CONTINUITY ROWS (advection + implicit mixing + implicit burning)
    if lnuc
        Ys_row = rws.row_z
        Yf_row = rws.row_f1
        fm_row = rws.row_f2
        faces = nothing
        if cfg.hydro.balanced_isotope_flux
            # Use the as-yet unwritten nuclear rows for the interior face
            # values. Each species copies its own faces into Yf_row before
            # overwriting that row. No temporary Dual matrix per assembly.
            faces = view(reshape(R,neqn,nb),L.iy0+1:L.iy0+ny,1:nz)
            balanced_faces!(faces,Yθ,rθ,rcθ,ur,nz)
        end
        for i in 1:ny
            iy = idx_Y(L, i)
            _isotope_row!(Ys_row,Yf_row,fm_row,Yθ,i,faces,rws,bc,nz,
                          cfg.mesh.mode == :lagrangian,ltdc)
            @inbounds for k in 1:nz
                off = (k - 1) * neqn
                R[off + iy] = (dmn[k] * Yn[i, k] - old.dm[k] * old.Y_nuc[i, k]) / dt +
                              (dmdt[k + 1] * Yf_row[k + 1] - dmdt[k] * Yf_row[k]) +
                              (fm_row[k + 1] - fm_row[k]) -
                              dmθ[k] * Ydot_z[i, k]
            end
            R[(nb - 1) * neqn + iy] = δ[(nb - 1) * neqn + iy]
        end
    end

    # 6h. TDC TURBULENT VELOCITY ROW (IW) for j = 1..nb
    if ltdc
        @inbounds for j in 1:nb
            off = (j - 1) * neqn
            R[off + L.iw] = R_tdc[j]
        end
    end

    return R
end
