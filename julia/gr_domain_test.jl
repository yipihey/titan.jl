#!/usr/bin/env julia
"""
    gr_domain_test.jl

Stage 5 (docs/POPIII_PROTO.md): the domain of the GR_CORR gravity multiplier `TitanResidFast._gr_factors!`. No floors: where the iterate is non-physical
(1 + u²/c² − 2 G m_g/(r c²) <= 0, ρ <= 0, P <= 0, ...) fgr is NaN, the momentum rows are non-finite and the Newton iteration rejects the iterate; a regular centre takes the exact
r -> 0 limit. A uniform-density sphere of 1e5 Msun (gamma = 4/3, mu = 1), lgrid = 3, with one Float64 residual evaluation per case.
"""
ENV["TITAN_NOLIB"] = "1"; ENV["TITAN_MEQN"] = "5"; ENV["TITAN_MGR"] = "120"
using Printf
const JDIR = @__DIR__
for f in ("TitanDriver", "JuliaPhysics", "TitanResidFast", "BlockSolver", "TitanCore", "Z0Physics", "TitanMaterials", "ProblemSetup")
    include(joinpath(JDIR, f * ".jl"))
end
const TD = TitanDriver; const TF = TD.TF; const TX = TitanResidFast; const PS = ProblemSetup
const G = 6.67430e-8; const cl = 2.99792458e10; const Msun = 1.98847e33
function case(label, Rrat; n = 40, M = 1e5 * Msun, u0 = 0.0)
    Rs = 2G * M / cl^2; R = Rrat * Rs
    rI = collect(range(0.0, R; length = n + 1)); ρ = fill(M / (4π * R^3 / 3), n)
    Pc = 0.05 * G * M^2 / (4π * R^4) ; Rg = 8.314462618e7; T = fill(Pc / (ρ[1] * Rg), n)
    TX.GR_CORR[] = false; TX.HYDROSTATIC[] = false; TX.TDC_ON[] = false; TX.MATERIAL[] = nothing; TX.XMINT[] = Float64[]; TX.PEXT[] = NaN
    PS.build!(; rI, rho = ρ, T, u = fill(u0, n + 1), geom = 2, lgrid = 3, inner = :wall, outer = :free, pext = Pc, selfgrav = true, rad = false, gam = 4 / 3, gmu = 1.0,
              av = (ql0 = 0.0, ql1 = 0.1, cq1 = 0.0, cq2 = 0.5))
    a = Int(TF.getscalar(:ngrs)); b = Int(TF.getscalar(:ngre))
    TX.REGULAR_CENTRE[] = true; TX.XMINT[] = copy(TF.var(:xmn)::Vector{Float64}); TX.PEXT[] = Pc; TX.GR_CORR[] = true; TX.ECOMPAT[] = true; TX.GASROW[] = true
    PS.install_julia!(BlockSolver); TD.MSGIO[] = devnull
    TF.setscalar!(:dtime, 1.0)
    c = TX.context(; dt = 1.0); R_ = zeros(c.neqn, c.nb); ws = TX.getws(Float64, c.mgr)
    TX.residual!(R_, ws, c, zeros(c.neqn * c.nb))
    W = ws.a; f = W.fgr[a:b+1]; iu = c.ix[4]
    rows = R_[iu, :]
    (; label, fgr_c = f[1], fgr_1 = f[2], fgr_out = f[end], nnan = count(isnan, f), allnan = all(isnan, f[2:end]), rowsfinite = all(isfinite, rows[(a-c.k0+2):(b-c.k0+1)]))
end
r1 = case("weak field, R = 1e3 Rs", 1e3); println(r1)
r2 = case("very compact, R = 0.2 Rs (m_g <= 0: 1PN breakdown)", 0.2); println(r2)
r3 = case("compact, R = 5 Rs (physical)", 5.0); println(r3)
# direct perturbations of the iterate's arrays (one residual evaluation's workspace, then `_gr_factors!` again): each non-physical condition gives NaN, never a clamp
function perturb(what)
    n = 40; M = 1e5 * Msun; Rs = 2G * M / cl^2; R = 5Rs
    case("setup", 5.0)
    c = TX.context(; dt = 1.0); ws = TX.getws(Float64, c.mgr); R_ = zeros(c.neqn, c.nb); TX.residual!(R_, ws, c, zeros(c.neqn * c.nb))
    W = ws.a; a = c.ngrs; b = c.ngre; k = (a + b) ÷ 2
    what == :gam2 && (for j in k:b+1; W.xm[j] *= 60; end)       # 2 G m_g/(r c^2) > 1
    what == :pneg && (W.pg[k] = -1e30)                           # P <= 0
    what == :dneg && (W.d[k] = -1.0)                             # rho <= 0
    TX._gr_factors!(W, c, c.fedd, Float64)
    f = W.fgr[a:b+1]; (count(isnan, f), count(!isnan, f))
end
p1 = perturb(:gam2); p2 = perturb(:pneg); p3 = perturb(:dneg); println((; p1, p2, p3))
ok = isfinite(r1.fgr_c) && r1.nnan == 0 && abs(r1.fgr_c - r1.fgr_1) < 1e-5 && r1.rowsfinite &&
     r2.nnan > 0 && !r2.rowsfinite && r3.nnan == 0 && r3.rowsfinite && r3.fgr_1 > 1.0 && p1[1] > 0 && p2[1] > 0 && p3[1] > 0
println(ok ? "GR DOMAIN TEST PASSED" : "GR DOMAIN TEST FAILED"); exit(ok ? 0 : 1)
