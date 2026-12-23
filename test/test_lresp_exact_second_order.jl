# Exact second-order AD of the TDC linear response (`LinearResponse.lresp_eval_lifted`): the lifted response partials are the
# exact nested-ForwardDiff directional derivatives of the first-order AD response Jacobian (no finite differences).
# Zones: ABN02 IC (cold neutral), partially ionized H/He (ionization front), and the same front with metals (Z = 1e-4,
# `metal_ions_fixed_hhe` lifted recursively through the metal-field IFT).
# Checks per zone, for an outer Dual with C = 6 lanes (random directions, one lane identically zero):
#   (a) lifted partials == independent reference: full nested Hessian by ForwardDiff.jacobian of the vec'ed response Jacobian
#       over ALL inputs (different seeding / chunking than the production routine), contracted with the lane directions;
#   (b) Richardson (5-point) differences of the first-order AD Jacobian at several steps h converge to the exact value
#       (error shrinks from h = 1e-2 .. 1e-4 and the best step agrees to the stated tolerance);
#   (c) values (p, u, J) of the lifted object are bit-identical to the Float64 evaluation; the zero lane has zero partials;
#   (d) the metal fields are second-order exact on their own: the nested `metal_ions_fixed_hhe` moments vs Richardson.
# Run standalone:  julia -t 4 --project=. test/test_lresp_exact_second_order.jl
using Test
using Random
using LinearAlgebra
using ForwardDiff
using ForwardDiff: Dual, value, partials
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.Residuals
using Titan.MultigroupRad
using Titan.NucNet
using Titan.FreeEnergyEOS
using Titan.LinearResponse
const LR = Titan.LinearResponse

@testset "Scaled directional response survives a unit-column overflow" begin
    # At zero the value and gradient are finite. The unit second
    # derivative is 2e320, but the requested product is only 2e220.
    response(z) = [(1e160*z[1])^2,z[2]^2]
    entry = LR.LRespEntry()
    function probe(scale,cache)
        ins = [Dual{Nothing}(0.,scale,0.),Dual{Nothing}(1.,0.,1.)]
        LR.lresp_eval_lifted(response,ins,0;entry=cache)
    end
    direct = probe(1e-100,nothing)
    @test partials(direct.dp[1],1) ≈ 2e220
    for _ in 1:2
        result = probe(1e-100,entry)
        @test partials(result.dp[1]) == partials(direct.dp[1])
        @test partials(result.du[2],2) == 2
    end
    @test !isfinite(entry.H[1,1,1])
    @test !isfinite(partials(probe(1.,entry).dp[1],1))
end
include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))

const _LR_CFG = load_config(joinpath(@__DIR__, "..", "configs", "popiii_default.toml"))

"""`(f_local, v, ns)` of one zone."""
function _lr_zone(; rho, T, x, E, NH2, NoH, NoHe1, NoHe2, dr, Y_nuc = nothing, cfg = _LR_CFG)
    ng = cfg.radiation.ngroups; ns = length(x)
    f, ins, _ = Residuals._lresp_setup(rho, T, x, E, NH2, NoH, NoHe1, NoHe2, dr, cfg, ng, ns, cfg.radiation.enabled, Y_nuc)
    return f, Float64.(ins), ns
end

function _front_zone(; Y_nuc = nothing)
    cfg = _LR_CFG; ng = cfg.radiation.ngroups
    bsrc = zeros(ng); planck_group_fracs!(bsrc, 8.0e4, ng, cfg.radiation.edges_ev)
    bcmb = zeros(ng); planck_group_fracs!(bcmb, cfg.radiation.t_cmb, ng, cfg.radiation.edges_ev)
    E = [A_RAD * 8.0e4^4 * bsrc[g] * 0.25 * (1.0e13 / 1.5e14)^2 + A_RAD * cfg.radiation.t_cmb^4 * bcmb[g] for g in 1:ng]
    return _lr_zone(; rho = 2.2e-20, T = 7109.493124925937,
                    x = [0.704638078881554, 2.9546192111844596e-6, 0.352319049440777, 0.14895444666396615,
                         0.704638078881554, 2.953629211184459e-7],
                    E, NH2 = 1.0e10, NoH = 1.0e18, NoHe1 = 1.0e17, NoHe2 = 1.0e15, dr = 1.0e13, Y_nuc)
end

function _abn02_zone(; Y_nuc = nothing)
    prob = build_abn02_state(; nz = 4, include_dm = true, include_convection = true,
                             include_nucnet = true, include_neutrinos = true, integrator = :trbdf2, dt_init = 2.0e6, newton_tol = 1.0e-6)
    st, cfg = prob.st, prob.cfg; k = 1
    return _lr_zone(; rho = st.rho[k], T = st.T[k], x = st.x_chem[:, k], E = st.E[:, k], NH2 = 1.0e10, NoH = 1.0e18,
                    NoHe1 = 1.0e17, NoHe2 = 1.0e15, dr = st.r[k + 1] - st.r[k], Y_nuc, cfg)
end

"""Primordial abundances with metal mass fraction `Z` (C:O = 0.3:0.7 by mass)."""
function _metal_Y(Z)
    Y = primordial_composition(0.75 * (1 - Z), 0.25 * (1 - Z))
    Y[NucNet.IDX[:c12]] = 0.3 * Z / 12.0
    Y[NucNet.IDX[:o16]] = 0.7 * Z / 16.0
    return Y
end

# first-order AD response Jacobian (value and J) at a Float64 point
_lr_J(f, z, m) = LR._lr_val_jac(f, z, m)[2]

"""Independent reference `dJ[i, j, c] = Σ_l ∂J_ij/∂z_l D[l, c]` from the full (n_in-wide) nested Hessian."""
function _dJ_reference(f, v, m, D)
    n = length(v)
    # declared tag order (outer ≺ inner), independent of the compile-order counter of `ForwardDiff.Tag`
    function Jvec(z::AbstractVector{S}) where {S}
        g = w -> f(vcat(w, z[(m + 1):n]))
        w0 = z[1:m]
        return vec(ForwardDiff.jacobian(g, w0, ForwardDiff.JacobianConfig(g, w0, ForwardDiff.Chunk(w0), LR._LRTagInner()), Val{false}()))
    end
    H = ForwardDiff.jacobian(Jvec, v, ForwardDiff.JacobianConfig(Jvec, v, ForwardDiff.Chunk{2}(), LR._LRTagOuter()), Val{false}())  # (ny m) × n
    ny = size(H, 1) ÷ m
    K = size(D, 2)
    out = zeros(ny, m, K)
    for c in 1:K
        out[:, :, c] = reshape(H * D[:, c], ny, m)
    end
    return out
end

function _dJ_richardson(f, v, m, D, h_rel)
    n = length(v); K = size(D, 2); out = nothing
    for c in 1:K
        d = D[:, c]
        rn = maximum(abs(d[l]) / (abs(v[l]) > 0 ? abs(v[l]) : 1.0) for l in 1:n)
        rn == 0.0 && continue
        h = h_rel / rn
        J(s) = _lr_J(f, v .+ s .* d, m)
        r = (8 .* (J(h) .- J(-h)) .- (J(2h) .- J(-2h))) ./ (12h)
        out === nothing && (out = zeros(size(r, 1), size(r, 2), K))
        out[:, :, c] = r
    end
    return out
end

_normwise(A, B) = maximum(maximum(abs, A[:, :, c] .- B[:, :, c]) / max(maximum(abs, B[:, :, c]), 1e-300)
                          for c in 1:size(B, 3) if any(!iszero, B[:, :, c]))

function _lifted_dJ(f, v, ns, D; entry = nothing)
    K = size(D, 2); m = 2 + ns; n = length(v)
    Dt = Dual{ForwardDiff.Tag{Nothing,Float64},Float64,K}
    ins = [Dt(v[l], ForwardDiff.Partials(ntuple(c -> D[l, c], Val(K)))) for l in 1:n]
    d = LR.lresp_eval_lifted(f, ins, ns; entry)
    dJ = zeros(m, m, K)
    for c in 1:K
        for j in 1:m
            dJ[1, j, c] = partials(d.dp[j])[c]; dJ[2, j, c] = partials(d.du[j])[c]
            for a in 1:ns; dJ[2 + a, j, c] = partials(d.dS[a, j])[c]; end
        end
    end
    return d, dJ
end

"""Thermodynamic outputs `(Γ₁, δ, c_P, ∇_ad)` of the TDC response at frequency `ω` from the lifted response of `ins`."""
function _lr_thermo(f, ins, ns, ω; entry = nothing)
    d = LR.lresp_eval_lifted(f, ins, ns; entry)
    th = LR.lresp(d, ω)
    return [th.gam1, th.del, th.cp, th.nad]
end

@testset "Exact second-order AD of the linear response" begin
    # (label, zone, check Richardson on the response Jacobian J itself, tolerance (normwise) of that check).  The ABN02 zone
    # is a stiff, cancellation-dominated map (entries of J carry round-off of order eps * 1e30, so ANY finite difference of
    # J there is noise: error grows like 1/h); it is checked at the level of the thermodynamic outputs instead.
    cases = (("ABN02 IC zone", () -> _abn02_zone(), false, 0.0),
             ("ionization-front zone", () -> _front_zone(), true, 1.0e-6),
             ("ionization-front zone + metals Z=1e-4", () -> _front_zone(; Y_nuc = _metal_Y(1.0e-4)), true, 1.0e-6),
             ("ABN02 IC zone + metals Z=1e-4", () -> _abn02_zone(; Y_nuc = _metal_Y(1.0e-4)), false, 0.0))
    for (label, mk, fdJ, tolJ) in cases
        @testset "$label" begin
            f, v, ns = mk()
            m = 2 + ns; n = length(v); K = 6
            rng = MersenneTwister(7)
            D = [v[l] * 0.5 * randn(rng) for l in 1:n, c in 1:K]
            D[:, K] .= 0.0                                   # inactive lane
            d, dJ = _lifted_dJ(f, v, ns, D)                  # no memo: directional nested pass along the 5 active lanes
            # memoized path: a lift along ONE active lane stays directional (no Hessian built); the next lift builds the full
            # Hessian H of the response and contracts; further lifts are pure contractions
            ent = LR.LRespEntry()
            _, dJa = _lifted_dJ(f, v, ns, D[:, [1, K]]; entry = ent)
            @test ent.H === nothing
            _, dJb = _lifted_dJ(f, v, ns, D; entry = ent)
            @test ent.H !== nothing
            _, dJc = _lifted_dJ(f, v, ns, D; entry = ent)
            @test dJc == dJb
            # (c) value parts are the Float64 evaluation; inactive lane has zero partials
            y0, J0 = LR._lr_val_jac(f, v, m)
            @test value(d.p) === y0[1] && value(d.u) === y0[2]
            @test all(value(d.dp[j]) === J0[1, j] && value(d.du[j]) === J0[2, j] for j in 1:m)
            @test all(value(d.dS[a, j]) === J0[2 + a, j] for a in 1:ns, j in 1:m)
            @test all(iszero, dJ[:, :, K])
            @test all(partials(d.p)[c] == sum(J0[1, l] * D[l, c] for l in 1:m) for c in 1:K - 1)
            # (a) independent full nested Hessian (different seeding / chunking than production)
            ref = _dJ_reference(f, v, m, D)
            e_ref = _normwise(dJb, ref)
            @info "$label: Hessian-contracted lift vs full-Hessian reference, normwise rel err = $e_ref"
            @test e_ref < 1.0e-12
            if fdJ     # directional passes agree with the Hessian contraction up to the round-off of the two summation orders
                e_dir = max(_normwise(dJ, dJb), _normwise(dJa[:, :, 1:1], dJb[:, :, 1:1]))
                @info "$label: directional lift vs Hessian contraction, normwise rel err = $e_dir"
                @test e_dir < 1.0e-9
            end
            # (b) Richardson differences converge to the AD value
            if fdJ
                errs = [_normwise(_dJ_richardson(f, v, m, D, h), dJ) for h in (1.0e-2, 1.0e-3, 1.0e-4)]
                @info "$label: Richardson(h = 1e-2, 1e-3, 1e-4) of the AD Jacobian vs lifted, normwise rel err = $errs"
                @test minimum(errs) < tolJ
                @test errs[2] < errs[1]                      # converging towards the AD value as h decreases from 1e-2
            end
            # (b') the same at the level of the TDC thermodynamics (Γ₁, δ, c_P, ∇_ad at ω = 1e-9): partials of the lifted
            #      response propagated through `lresp` vs Richardson differences of the Float64 thermodynamics
            ω = 1.0e-9
            Dt = Dual{ForwardDiff.Tag{Nothing,Float64},Float64,1}
            d1 = D[:, 1]
            insD = [Dt(v[l], ForwardDiff.Partials((d1[l],))) for l in 1:n]
            th_ad = _lr_thermo(f, insD, ns, ω)
            g_ad = [partials(x)[1] for x in th_ad]
            th0 = _lr_thermo(f, v, ns, ω)
            # same through the memoized Hessian (second lift of an entry): the thermodynamic partials agree with the directional ones
            ent2 = LR.LRespEntry()
            _lr_thermo(f, insD, ns, ω; entry = ent2); _lr_thermo(f, insD, ns, ω; entry = ent2)
            g_H = [partials(x)[1] for x in _lr_thermo(f, insD, ns, ω; entry = ent2)]
            @test ent2.H !== nothing
            @test maximum(abs.(g_H .- g_ad) ./ max.(abs.(g_ad), 1e-8 .* abs.(th0))) < 1.0e-5   # thermodynamics amplify the round-off of the two summation orders
            @test all(value(th_ad[k]) === th0[k] for k in 1:4)
            terr = Float64[]
            for h in (1.0e-3, 1.0e-4, 1.0e-5)
                T(s) = _lr_thermo(f, v .+ s .* d1, ns, ω)
                fd = (8 .* (T(h) .- T(-h)) .- (T(2h) .- T(-2h))) ./ (12h)
                push!(terr, maximum(abs.(fd .- g_ad) ./ max.(abs.(g_ad), 1e-8 .* abs.(th0))))
            end
            @info "$label: thermodynamic outputs, Richardson(h = 1e-3, 1e-4, 1e-5) vs lifted partials, max rel err = $terr"
            @test minimum(terr) < 1.0e-4
        end
    end

    @testset "metal moments: nested metal_ions_fixed_hhe vs Richardson" begin
        # (ρ, T, nH2, nH, nHp, nHe, nHep, nHepp, ne_k) of a partially ionized gas; metals C+O at Z = 1e-4 by mass
        ρ0 = 1.0e-9; T0 = 9.0e3
        X = 0.75; Yh = 0.25
        nHt = ρ0 * X / M_H; nHet = ρ0 * Yh / M_HE
        xp = 0.3; xhe1 = 0.1; xhe2 = 0.02
        sp0 = [0.0, nHt * (1 - xp), nHt * xp, nHet * (1 - xhe1 - xhe2), nHet * xhe1, nHet * xhe2]
        ne0 = nHt * xp + nHet * (xhe1 + 2xhe2)
        Yn = _metal_Y(1.0e-4)
        scal = [ρ0, T0, sp0..., ne0]
        function moments(p::AbstractVector{S}) where {S}      # p = relative perturbations of the 9 inputs
            q = [scal[i] * (1 + p[i]) for i in 1:9]
            hi = metal_ions_fixed_hhe(q[1], q[2], q[3], q[4], q[5], q[6], q[7], q[8], q[9], metal_comp_from_nuc(q[1], Yn, NucNet.ZZ, NucNet.AA))
            return [hi.n_I, hi.n_I_ion, hi.ne_I, hi.S53_I, hi.v_ub_I, hi.f_id_I, hi.e_ion_I]
        end
        p0 = zeros(9)
        # second derivative: d/dε of the first-order AD Jacobian along a direction u
        u = [0.3, -0.5, 0.2, 0.4, -0.3, 0.6, 0.1, -0.2, 0.5]
        Jfun(s) = ForwardDiff.jacobian(moments, s .* u)
        # exact: nested
        g(ε) = vec(ForwardDiff.jacobian(moments, [u[i] * ε[1] for i in 1:9]))
        H_ad = ForwardDiff.jacobian(g, [0.0])
        for e in H_ad
            @test isfinite(e)
        end
        h = 1.0e-3
        H_fd = (8 .* (vec(Jfun(h)) .- vec(Jfun(-h))) .- (vec(Jfun(2h)) .- vec(Jfun(-2h)))) ./ (12h)
        sc = max(maximum(abs, H_ad), 1e-300)
        @info "metal moments: nested vs Richardson(1e-3) normwise = $(maximum(abs, vec(H_ad) .- H_fd) / sc)"
        @test maximum(abs, vec(H_ad) .- H_fd) / sc < 1.0e-6
    end
end

@testset "Residual values are unchanged by the exact second-order lift (bit-identical to the Float64 path)" begin
    nz = 16
    for (label, hot, θ, dt) in (("ABN02 IC", false, 1.0, 2.0e6), ("hot convective, θ=0.5", true, 0.5, 1.0e5))
        prob = build_abn02_state(; nz, include_dm = true, include_convection = true, include_nucnet = true,
                                 include_neutrinos = true, mesh_mode = :lagrangian)
        st, cfg, bc = prob.st, prob.cfg, prob.bc
        old = build_old_stage(st, cfg)
        st.w[2:nz] .= 1.0e3
        hot && (for k in 1:(nz ÷ 2); st.T[k] *= 3.0; end)
        L = EqLayout(cfg); sc = Residuals.compute_scales(st, cfg)
        n = L.neqn * (nz + 1)
        R = zeros(n); Residuals.residual!(R, zeros(n), st, old, sc, cfg, bc, L, dt, θ)
        # outer Dual with 5 lanes (the width of a colored band pass), pseudo-random seeds on every unknown
        C = 5
        D5 = Dual{ForwardDiff.Tag{Nothing,Float64},Float64,C}
        rng = MersenneTwister(11)
        δd = [D5(0.0, ForwardDiff.Partials(ntuple(_ -> randn(rng), Val(C)))) for _ in 1:n]
        Rd = Vector{D5}(undef, n)
        Residuals.residual!(Rd, δd, st, old, sc, cfg, bc, L, dt, θ)
        @test all(value(Rd[i]) === R[i] for i in 1:n)
        @test all(isfinite, (partials(Rd[i])[c] for i in 1:n, c in 1:C))
        # warm memoized cache (base, Hessian reused) gives the same partials bit for bit
        pre = Residuals.precomp_nuc_eos(st, old, cfg, θ)
        Rw1 = Vector{D5}(undef, n); Rw2 = Vector{D5}(undef, n)
        Residuals.residual!(Rw1, δd, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre)
        Residuals.residual!(Rw2, δd, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre)
        @test all(value(Rw1[i]) === R[i] && value(Rw2[i]) === R[i] for i in 1:n)
        @test all(partials(Rw1[i]) == partials(Rw2[i]) for i in 1:n)
        # Force every populated nuclear response cache to use the
        # original directions. A unit column may have overflowed even
        # when all directional partials are representable.
        dynamic = [e for e in pre.entries if e.Hdyn !== nothing]
        @test !isempty(dynamic)
        for e in dynamic
            fill!(e.Hdyn,NaN)
        end
        Residuals.residual!(Rw2, δd, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre)
        @test all(value(Rw2[i]) === R[i] for i in 1:n)
        @test all(isfinite, (partials(Rw2[i])[c] for i in 1:n, c in 1:C))
        for c in 1:C
            @test [partials(x,c) for x in Rw2] ≈ [partials(x,c) for x in Rw1]
        end
        @info "$label: residual values === Float64 path; cold vs warm partials max rel diff = $(maximum(maximum(abs.(collect(partials(Rd[i]) .- partials(Rw1[i])))) / max(maximum(abs.(collect(partials(Rd[i])))), 1e-300) for i in 1:n))"
    end
end
