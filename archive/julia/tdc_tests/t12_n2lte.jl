# Stage 2d: G2Opacity.n2_lte (and means / means_fast / group_fast populations, z0/opacity.jl level_pops) from ln-occupation differences:
#   finite and correct for n_e = 1e10 … 1e27 cm⁻³ and T = 1e4 … 1e9 K; agreement with the old formula (exp(ln w) quotients) where that does not underflow;
#   ForwardDiff vs central FD.  usage: julia --project=<env with ForwardDiff> t12_n2lte.jl   (exit code 1 on any FAIL)
using Printf, ForwardDiff
include(joinpath(@__DIR__, "..", "Z0Physics.jl")); include(joinpath(@__DIR__, "..", "ContinuumOpacity.jl")); include(joinpath(@__DIR__, "..", "G2Opacity.jl"))
const G2O = G2Opacity; const COp = ContinuumOpacity; const Z0 = Z0Physics; const NLEV = G2O.NLEV
const NFAIL = Ref(0)
check(name, ok::Bool, detail = "") = (println(ok ? "PASS " : "FAIL ", name, "  ", detail); ok || (NFAIL[] += 1); ok)
rel(a, b) = abs(a - b) / max(abs(a), abs(b), 1e-300)

function n2_old(T, nH0, Nion, Nneu)       # the pre-Stage-2d formula (quotients of exp(ln w))
    kT = COp.kB * T; χH = Z0.χH
    w = ntuple(n -> Z0.occupation(n, 1, Nion, Nneu), NLEV)
    U = sum(n^2 * exp(-χH * (1 - 1 / n^2) / kT) * w[n] / w[1] for n in 1:NLEV)
    nH0 * 4 * exp(-χH * 0.75 / kT) * w[2] / w[1] / U
end

function n2_big(T, nH0, Nion, Nneu)       # the old formula in 300-bit BigFloat (no underflow): the reference
    setprecision(BigFloat, 300) do
        kT = BigFloat(COp.kB) * BigFloat(T); χH = BigFloat(Z0.χH); Ni = BigFloat(Nion); Nn = BigFloat(Nneu)
        w = ntuple(n -> exp(Z0.ln_occupation(n, 1, Ni, Nn)), NLEV)
        U = sum(n^2 * exp(-χH * (1 - BigFloat(1) / n^2) / kT) * w[n] / w[1] for n in 1:NLEV)
        Float64(BigFloat(nH0) * 4 * exp(-χH * 3 / 4 / kT) * w[2] / w[1] / U)
    end
end
nes = 10.0 .^ (10:0.5:27); Ts = 10.0 .^ (4:0.5:9)
# neutral perturber density: three regimes (ionised: 1e-6 ne; partially: 0.1 ne; neutral: 10 ne)
wbig = 0.0; wbigloc = (0.0, 0.0); nbigc = 0; nbad = 0; nold_fail = 0; nold_cmp = 0; wrel = 0.0; wloc = (0.0, 0.0); nneg = 0; nbig = 0
for ne in nes, T in Ts, fn in (1e-6, 0.1, 10.0)
    global nbad, nbig, nold_cmp, nold_fail, wrel, wloc, wbig, wbigloc, nbigc
    Nneu = fn * ne; nH0 = Nneu * 0.9; Nion = ne
    v = G2O.n2_lte(T, nH0, Nion, Nneu)
    (isfinite(v) && v >= 0) || (nbad += 1; continue)
    v <= nH0 * (1 + 1e-12) || (nbig += 1)
    b = n2_big(T, nH0, Nion, Nneu)
    if b > 1e-290; nbigc += 1; r = rel(v, b); r > wbig && (wbig = r; wbigloc = (ne, T)); else (v == 0 || rel(v, b) < 1e-6) || (nbad += 1); end
    o = n2_old(T, nH0, Nion, Nneu)
    if isfinite(o) && o > 0 && !(o == 0)
        nold_cmp += 1; r = rel(v, o); r > wrel && (wrel = r; wloc = (ne, T))
    else
        nold_fail += 1
    end
end
check("n2_lte finite, ≥ 0 on n_e 1e10…1e27 × T 1e4…1e9 × 3 neutral regimes", nbad == 0, "non-finite/negative: $nbad of $(length(nes) * length(Ts) * 3)")
check("n2_lte ≤ n_H0 (population fraction)", nbig == 0, "violations: $nbig")
check("n2_lte vs BigFloat(300 bit) reference of the old formula (ref > 1e-290): ≤ 1e-13 relative", wbig <= 1e-13, @sprintf("%d states, worst %.2e at %s", nbigc, wbig, wbigloc))
check("n2_lte vs old formula where old is finite and nonzero (old has its own exp-quotient round-off): ≤ 1e-13", wrel <= 1e-13, @sprintf("%d states compared, worst %.2e at (ne,T) = %s; old formula failed (NaN/0) in %d states, new finite in all", nold_cmp, wrel, wloc, nold_fail))
# the previously failing case (diagB): n_e = 3.4e24 … 1e27 at T 1.4e8
let v = G2O.n2_lte(1.385e8, 3.396e22, 3.441e24, 3.4e22 + 1.4e23), o = n2_old(1.385e8, 3.396e22, 3.441e24, 3.4e22 + 1.4e23)
    check("n2_lte at the S16 core state (T 1.385e8, n_e 3.4e24): finite, = BigFloat reference (n = 2 fully dissolved: 0)", isfinite(v) && v == n2_big(1.385e8, 3.396e22, 3.441e24, 3.4e22 + 1.4e23), @sprintf("new %.4g old %.4g", v, o))
end
let v = G2O.n2_lte(1.142e8, 3.17e20, 5e25, 3.17e20 + 1e24), o = n2_old(1.142e8, 3.17e20, 5e25, 3.17e20 + 1e24)
    check("n2_lte, n_e = 5e25 (old: NaN): finite, = BigFloat reference", isfinite(v) && !isfinite(o) && v == n2_big(1.142e8, 3.17e20, 5e25, 3.17e20 + 1e24), @sprintf("new %.4g old %.4g", v, o))
end
# ForwardDiff vs central FD (4th-order), d/dT, d/dNion, d/dNneu, in a regime where the function is smooth (T ≥ 1e4; w_n not flushed)
wd = 0.0; wdl = ""
for (ne, fn) in ((1e12, 1e-3), (1e16, 0.1), (1e20, 1e-2), (1e22, 1.0), (1e23, 1e-1), (1e24, 1e-3)), T in (1e4, 3e4, 1e6, 1e8)
    Nneu = fn * ne; nH0 = Nneu
    global wd, wdl
    f1(t) = G2O.n2_lte(t, nH0, ne, Nneu); f2(x) = G2O.n2_lte(T, nH0, x, Nneu); f3(x) = G2O.n2_lte(T, nH0, ne, x)
    for (nm, f, x0) in (("T", f1, T), ("Nion", f2, ne), ("Nneu", f3, Nneu))
        d = ForwardDiff.derivative(f, x0); h = 1e-5 * x0
        fd = (8 * (f(x0 + h) - f(x0 - h)) - (f(x0 + 2h) - f(x0 - 2h))) / (12h)
        (isfinite(d) && abs(d) * x0 > 1e-3 * f(x0)) || continue
        r = rel(d, fd); r > wd && (wd = r; wdl = "$nm ne=$ne T=$T")
    end
end
check("n2_lte: ForwardDiff derivative vs central FD (T, N_ion, N_neu)", wd < 1e-5, @sprintf("worst %.2e (%s)", wd, wdl))
let d = ForwardDiff.derivative(t -> G2O.n2_lte(t, 3e22, 1e26, 1e24), 1e8)
    check("n2_lte: ForwardDiff finite at n_e = 1e26 (old: NaN)", isfinite(d) && d == 0, @sprintf("dn2/dT = %.4g", d))
end

# means / means_fast / group_fast at extreme n_e: finite, and means_fast populations consistent with means (same physics, different quadrature → loose)
for (ne, T) in ((1e25, 1e8), (1e26, 1e8), (1e27, 3e8), (3e24, 1.4e8), (1e22, 1e6))
    nH = ne; n1 = 1e-3 * nH; np = ne; nHe = 0.08 * nH; nHep = 0.04 * nH; nHepp = 0.03 * nH
    n2 = G2O.n2_lte(T, n1, np + nHep + nHepp, n1 + nHe)
    kw = (; n1, n2, nH2 = 0.0, nHe, nHep, nHepp, nHp = np, ne = np + nHep + 2nHepp, nHm = 0.0, hbfP = true, Tw = T)
    ρ = 1.67e-24 * nH * 1.3
    mf = G2O.means_fast(ρ, T; kw...); ms = G2O.means(ρ, T; kw...)
    check(@sprintf("means_fast / means finite, ne %.0e T %.0e", ne, T), all(isfinite, mf) && all(isfinite, ms) && all(>(0), mf), @sprintf("fast %s  slow %s", string(round.(collect(mf), sigdigits = 4)), string(round.(collect(ms), sigdigits = 4))))
    dd = ForwardDiff.derivative(t -> G2O.means_fast(ρ, t; kw..., Tw = t)[1], T)
    check(@sprintf("means_fast ForwardDiff finite, ne %.0e T %.0e", ne, T), isfinite(dd), @sprintf("dκ_E/dT %.4g", dd))
end
# z0/opacity.jl level_pops at extreme density
let
    s = (nH0 = 1e22, nHe1 = 1e21, nHe0 = 0.0, nHe2 = 1e21, nHp = 1e26)
    pH, pHe = Z0.level_pops(1e8, s)
    check("Z0.level_pops finite at n_e = 1e26", all(isfinite, pH) && all(isfinite, pHe), @sprintf("pH[1:3] = %s", string(pH[1:3])))
end
println(NFAIL[] == 0 ? "ALL PASS" : "$(NFAIL[]) FAIL"); exit(NFAIL[] == 0 ? 0 : 1)
