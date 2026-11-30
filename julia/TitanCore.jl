"""
    TitanCore

Phase 5: Julia translations of the remaining per-step Fortran control routines
(reset, update{h,rh}, maxdel, timstp, totnrg). They operate on the mapped COMMON
blocks exactly like the Fortran (same arrays, same index ranges), so they can be
swapped one at a time into `TitanDriver.ROUTINES` and checked in flight against the
Fortran with `PortHarness`. Printing to the .out file is not reproduced (diagnostics only);
`totnrg!` writes the .nrg record itself when an IO is given.

Not bitwise by design: integer powers use Julia `^`, and real powers use Julia `pow`.
"""
module TitanCore

using ForwardDiff
import ..TitanDriver
const TD = TitanDriver
const TF = TD.TF

"Cached zero-copy views of COMMON arrays (the blocks never move, so the views stay valid)."
const VC = Dict{Symbol,Array}()
v(s::Symbol) = get!(() -> TF.var(s), VC, s)
push!(TF.ON_SWITCH, () -> empty!(VC))
# concretely typed accessors (type-stable loops; an untyped Array costs ~50x in update!)
vf(s::Symbol) = v(s)::Vector{Float64}
vm(s::Symbol) = v(s)::Matrix{Float64}
vi(s::Symbol) = v(s)::Vector{Int32}

"Real-exponent power. `PARITY[] = true` routes it to glibc libm (as the Fortran) for translation debugging."
const PARITY = Ref(false)
"""
FREE_OUTER[] (Population III, M1): the outermost interface moves under its own momentum equation (TitanResidFast.PEXT):
peq keeps its extrapolated velocity instead of imposing ur/uextr. Default false.
"""
const FREE_OUTER = Ref(false)
"""
DT_DYN[] (Population III, M1): cap the time step at DT_DYN[] × min over interfaces of the dynamical time
(r³/Gm)^½ (RHFC02 App. A2.2, there C_dyn = 1), m the interior mass. 0 (default) = TITAN's control only.
Needs gravity (cgrav > 0). TITAN's own control (stol) limits relative changes per step and lets dt grow 10× per
step; in a free-fall collapse that is far too coarse (M1a).
"""
const DT_DYN = Ref(0.0)
"Relative change, 0 where the old value is 0 (the regular centre, r = 0)."
@inline relchg(n, o) = o == 0.0 ? 0.0 : (n - o) / o
rpow(x::Float64, y::Float64) = PARITY[] ? ccall((:pow, "libm.so.6"), Float64, (Float64, Float64), x, y) : x^y
gi(s)::Int = Int(TD.g(s)); gf(s)::Float64 = Float64(TD.g(s))
s!(s, x) = TD.s!(s, x)

"BLAS isamax: 1-based index of the first element with maximal |x| among n elements of x[i0:inc:...]."
function isamax(n, x, i0, inc)
    n < 1 && return 0
    best = 1; m = abs(x[i0])
    @inbounds for i in 2:n
        a = abs(x[i0 + (i - 1) * inc])
        a > m && (best = i; m = a)
    end
    best
end

# ------------------------------------------------------------------ reset (reset.f)
const RESET_PAIRS1 = ((:tn, :to), (:dn, :do), (:rn, :ro), (:rmun, :rmuo), (:rmup1n, :rmup1o), (:rmum1n, :rmum1o),
                      (:dvoln, :dvolo), (:xmen, :xmeo), (:xmn, :xmo), (:un, :uo), (:egn, :ego), (:etn, :eto),
                      (:ern, :ero), (:frn, :fro), (:drdt, :drdto), (:dmdt, :dmdto), (:urel, :urelo), (:xnt, :xnto))
const RESET_PAIRS2 = ((:dsn, :dso), (:usn, :uso), (:pgn, :pgo), (:asn, :aso), (:egsn, :egso), (:etsn, :etso),
                      (:ersn, :erso), (:egrn, :egro), (:egrsn, :egrso), (:egtn, :egto), (:egtsn, :egtso),
                      (:egrtn, :egrto), (:egrtsn, :egrtso), (:frsn, :frso), (:chifn, :chifo), (:xken, :xkeo),
                      (:xkpn, :xkpo), (:xnen, :xneo), (:plfn, :plfo), (:cpn, :cpo), (:betan, :betao), (:delsn, :delso))
"""
COUPLED species (TitanResidFast.COUPLED, set by popiii_m2c): `CPLH[] = (; newstep, reset, update, dmax)` — called by peq! (old := new),
reset!, update! (x ← x e^δ) and maxdel! (clamp, convergence measure). `nothing` (default): TITAN's seven variables only.
"""
const CPLH = Ref{Any}(nothing)
function reset!()
    a, b = gi(:ngrs), gi(:ngre)
    # The state is restored first, then the coupled species are rebuilt from it: their reset evaluates the local chemistry (the initial guess of the retry) at the arrays' current
    # T, ρ, which must be the OLD level and not the failed iterate (a finite but wild iterate, ln x_H⁺ corrections of 12-20 in zone 7, gave NaN species and a NaN retry in every later
    # attempt: t_lag3 step 220; a NaN iterate was the case z100e step 32122 first handled).
    s!(:timen, gf(:timeo))
    for (n, o) in ((:tes, :teso), (:tew, :tewo), (:tel, :telo), (:teq, :teqo)); s!(n, gf(o)); end
    for (n, o) in RESET_PAIRS1; copyto!(view(vf(n), a-1:b+2), view(vf(o), a-1:b+2)); end
    for (n, o) in RESET_PAIRS2; copyto!(view(vf(n), a-1:b+1), view(vf(o), a-1:b+1)); end
    copyto!(view(vf(:avchin), a:b+1), view(vf(:avchio), a:b+1))
    CPLH[] === nothing || CPLH[].reset()
    nothing
end

"""
refresh!(): everything derived from the state (EOS/opacity, closure f, g, h, time-centred arrays) of the state `reset!` has just restored. The derived
arrays are rewritten by every update!, so after a reset they still hold the failed iterate; the first iteration of the retry (`step!`, DampedNewton) reads
the time-centred arrays and the closure, which a non-finite iterate (a crossed zone makes f NaN, `_sqrtdom`) left non-finite: every retry then failed at
its first iteration (docs/POPIII_PROTO.md Stage 8b). TR-BDF2 needs it as well (Stage 8d): predict! rebuilds only the peq-mode derived state, and db, dudr, the closure etc. of the failed iterate stayed non-finite in every retry.
"""
refresh!() = _ghost_and_derived!(:update, () -> TD.EOS[](), () -> TD.OPAC[]())

"""
posviol(): acceptance test of a converged state (docs/POPIII_PROTO.md Stage 8c). Returns `(what, k)` for the first zone `k` of the new time level with a non-positive
density, temperature or radiation energy density (`:rho`, `:T`, `:Er`), a non-positive zone width (`:dr`: r_{k+1} ≤ r_k) or a non-positive zone mass (`:dm`: x_me,k ≤ x_me,k+1,
the exterior mass decreases outward); `(:none, 0)` for a valid state. ρ, T, E_r are positive by construction of `update!` (`posfac`); Δr and Δm are not (r and x_me are
updated as x(1 + δ)), so the drivers call this after the last Newton iteration and treat a violation as a failed attempt (dt cut, state reset, `refresh!`).
"""
function posviol()
    a, b = gi(:ngrs), gi(:ngre); lrad = gi(:lrad) == 1
    rn, xmen, dn, tn, ern = vf(:rn), vf(:xmen), vf(:dn), vf(:tn), vf(:ern)
    @inbounds for k in a:b
        dn[k] > 0 || return (:rho, k)
        tn[k] > 0 || return (:T, k)
        lrad && !(ern[k] > 0) && return (:Er, k)
        rn[k+1] > rn[k] || return (:dr, k)
        xmen[k] > xmen[k+1] || return (:dm, k)
    end
    (:none, 0)
end

# ------------------------------------------------------------------ maxdel (maxdel.f)
"""
EDD_SCATTER[]: in the formal solution all of chi above kappa_P is scattering: S = (kappa_P B + (chi - kappa_P) J) / chi. Otherwise only electrons scatter, so where chi >> kappa_P + sigma_e (cool thin gas) chi emits at S ~ B:
50-1000 times the energy rows' emission, and that isotropic light lowers f and makes E < F/c when the F row integrates E inward.
"""
const EDD_SCATTER = Ref(false)
"""
EDDG_MU0[]: the outer g integrates down to mu = 0, as f does. TITAN stops at the last ray: on a log mesh that is mu = sqrt(2 dlnr) ~ 0.33 at dlnr = 0.06, so an isotropic field gives g = 0.65 for 0.5 and,
through the boundary condition E / aT^4 = (2g + 1) / 4g, E 12 % below the CMB. The F row carries that deficit inward with E ~ r^-2 where f ~ 1, as F/cE > 1.
"""
const EDDG_MU0 = Ref(false)
"""
`GLOBAL_NEWTON[]` (set by NewtonKrylov when its globalisation is active): the Newton hook has already limited the step (trust region + merit line search), so `maxdel!` does not
scale `rhs` or clamp the species, and measures convergence on the FULL Newton step `rhs / STEP_FRAC[]` (a step the globalisation cut is never "converged").
"""
const GLOBAL_NEWTON = Ref(false); const STEP_FRAC = Ref(1.0)
function maxdel!()
    a, b = gi(:ngrs), gi(:ngre); meqn = TF.PARAMS[:meqn]
    lhydr, lrad, ltur = gi(:lhydr), gi(:lrad), gi(:ltur)
    ni = b - a + 2; nc = b - a + 1
    rhs = vm(:rhs); kx = vi(:kx); dx = vf(:dx); cx = vf(:cx); rn = vf(:rn)
    fill!(kx, 0); fill!(dx, 0.0); cx[a:b] .= 0.0
    ir, im, id, iu, it, ie, iff = (gi(s) for s in (:ir, :im, :id, :iu, :it, :ie, :if))
    ltur == 0 || error("maxdel: ltur ≥ 1 not supported")
    flat = vec(rhs); base(i) = (a - 1) * meqn + i          # rhs(i, ngrs) in column-major
    pick!(i, n) = (kx[i] = isamax(n, flat, base(i), meqn); dx[i] = rhs[i, a + kx[i] - 1])
    thin = Int[]; δthin = Float64[]          # (corrections held out of dmax: none since the E_r floor went)
    if lhydr == 1 && lrad == 1
        pick!(ir, ni); pick!(im, ni); pick!(id, nc); pick!(iu, ni); pick!(it, nc); pick!(ie, nc); pick!(iff, ni)
        dmax = max(abs(dx[ir]), abs(dx[im]), abs(dx[id]), abs(dx[it]), abs(dx[ie])) + 1.0e-30
    elseif lhydr == 1 && lrad == 0
        pick!(ir, ni); pick!(im, ni); pick!(id, nc); pick!(iu, ni); pick!(it, nc)
        dmax = max(abs(dx[ir]), abs(dx[im]), abs(dx[id]), abs(dx[it])) + 1.0e-30
    elseif lhydr == 0 && lrad == 1
        pick!(ir, ni); pick!(it, nc); pick!(ie, nc); pick!(iff, ni)
        dmax = max(abs(dx[it]), abs(dx[ie])) + 1.0e-30
    else
        error("maxdel: unsupported lhydr/lrad")
    end
    cmax = 1.0e-30
    if gi(:lgrid) == 1 || GRIDMOVE[]
        @inbounds for k in a:b
            cx[k] = (rhs[ir, k+1] * rn[k+1] - rhs[ir, k] * rn[k]) / (rn[k+1] - rn[k])
        end
        kcx = isamax(nc, cx, a, 1)
        cmax = abs(cx[a + kcx - 1]) + 1.0e-30
    end
    s!(:cmax, cmax)
    CPLH[] === nothing || (dmax = max(dmax, CPLH[].dmax(rhs, a, b)))     # species: (clamped on the plain path, also in the boost pass), convergence measure
    GLOBAL_NEWTON[] && (dmax /= STEP_FRAC[])
    s!(:dmax, dmax)
    lboos = gi(:lboos)
    restore!() = (@inbounds for (j, k) in enumerate(thin); rhs[ie, k] = δthin[j]; end)
    lboos == 1 && (restore!(); return nothing)
    lboos > 1 && error("maxdel01")
    sc = GLOBAL_NEWTON[] ? 1.0 : min(min(1.0, gf(:dtol) / dmax), min(1.0, gf(:ctol) / cmax))
    if sc < 1.0
        neqn = gi(:neqn)
        @inbounds for k in a:b+1, i in 1:neqn; rhs[i, k] *= sc; end
    end
    restore!()
    nothing
end

# ------------------------------------------------------------------ timstp (timstp.f)
"S4: when the velocity extrapolation of peq would make the grid non-monotonic, start Newton from the old grid instead of halving dtime (default false: TITAN)."
const STATIC_FALLBACK = Ref(false)
"Moving interfaces on lgrid = 2 (TitanResidFast.GRIDVEL or GRIDEQ): maxdel limits the relative zone-width change per Newton iteration to ctol, TR-BDF2 combines the radii."
const GRIDMOVE = Ref(false)
"S4: functions `() -> dt_max` consulted at the end of timstp! (e.g. the composition criterion of StarMaterial). Empty = TITAN's rule."
const DT_HOOKS = Function[]
"""
S5: `DT_RULE[] = f(dt0) -> dt` replaces TITAN's relative-change rule (stol on every variable, tfac ∈ [0.1, 10]) at the end of
`timstp!`; `DT_HOOKS` caps still apply afterwards. A quasi-static star changes on its evolutionary time scale, yet the stol rule is
is not what limits a quasi-static star (smax 1e-4 … 7e-3 against stol 0.3); what does is Newton's convergence (see s5_run.jl `dt_rule`, `robust_step!`).
"""
const DT_RULE = Ref{Any}(nothing)
"""
S5: `EXTRAP_FRAC[]` (default Inf = TITAN): the initial Newton guess extrapolates every interface with its grid velocity,
r = r_old + (dr/dt) dt. For dt ≫ zone crossing time (quasi-static stars, dt ~ 1e2–1e6 yr, velocities 1e-3–1 cm/s noise) that overshoots the
neighbouring zones and peq halved dt until the grid was monotone again (dt collapsed to 1 s). The extrapolation interval of an
interface is limited to EXTRAP_FRAC × (its smaller adjacent zone width) / |dr/dt|: continuous, and exactly TITAN's for flows that move
less than a fraction of a zone per step. Replaces the all-or-nothing STATIC_FALLBACK.
"""
const EXTRAP_FRAC = Ref(Inf)
"Zones of Rosseland optical thickness above `ER_THICK[]` are left out of the E_r criterion of timstp! (0 = TITAN's rule)."
const ER_THICK = Ref(0.0)
"S6: zones with Rosseland optical depth from the surface below `ER_TAUMIN[]` are left out of the E_r criterion of timstp! (0 = TITAN's rule)."
const ER_TAUMIN = Ref(0.0)
"tfac and dtime as the last timstp! call found them (STOLCHEM in popiii_m2c.jl evaluates the rule again after the chemistry step)."
const TSTP_IN = Ref((0.0, 0.0))
function timstp!()
    TSTP_IN[] = (gf(:tfac), gf(:dtime))
    a, b = gi(:ngrs), gi(:ngre); neqn = gi(:neqn)
    lhydr, lrad, ltur = gi(:lhydr), gi(:lrad), gi(:ltur)
    ltur == 0 || error("timstp: ltur ≥ 1 not supported")
    ni = b - a + 2; nc = b - a + 1
    sx = vm(:sx); kx = vi(:kx); dx = vf(:dx); mgr = size(sx, 1)
    kx[1:neqn] .= 0; dx[1:neqn] .= 0.0
    ir, im, id, iu, it, ie, iff = (gi(s) for s in (:ir, :im, :id, :iu, :it, :ie, :if))
    rn, ro, xmen, xmeo, dn, do_, un, uo, unom, tn, to = (vf(s) for s in (:rn, :ro, :xmen, :xmeo, :dn, :do, :un, :uo, :unom, :tn, :to))
    flat = vec(sx); base(i) = (i - 1) * mgr + a          # sx(ngrs, i)
    pick!(i, n) = (kx[i] = isamax(n, flat, base(i), 1); dx[i] = sx[a + kx[i] - 1, i])
    if lhydr == 1
        ern, ero, frn, fro, frnom = lrad == 1 ? (vf(:ern), vf(:ero), vf(:frn), vf(:fro), vf(:frnom)) : (nothing, nothing, nothing, nothing, nothing)
        @inbounds for k in a:b+1
            sx[k, ir] = relchg(rn[k], ro[k])
            sx[k, im] = (xmen[k] - xmeo[k]) / xmeo[k]
            sx[k, id] = (dn[k] - do_[k]) / do_[k]
            sx[k, iu] = (un[k] - uo[k]) / unom[k]
            sx[k, it] = (tn[k] - to[k]) / to[k]
            if lrad == 1
                sx[k, ie] = (ern[k] - ero[k]) / ero[k]
                sx[k, iff] = (frn[k] - fro[k]) / frnom[k]
            end
        end
        if lrad == 1 && ER_TAUMIN[] > 0         # S6: E_r of zones optically thin from the surface does not limit Δt
            chifn = vf(:chifn); τ = 0.0
            @inbounds for k in b:-1:a
                τ += chifn[k] * dn[k] * (rn[k+1] - rn[k])
                τ < ER_TAUMIN[] && (sx[k, ie] = 0.0)
            end
        end
        if lrad == 1 && ER_THICK[] > 0         # E_r = aT⁴ in an opaque zone, so ΔE/E = 4 ΔT/T repeats the criterion on T four times tighter
            chifn = vf(:chifn)
            @inbounds for k in a:b
                chifn[k] * dn[k] * (rn[k+1] - rn[k]) > ER_THICK[] && (sx[k, ie] = 0.0)
            end
        end
        pick!(ir, ni); pick!(im, ni); pick!(id, nc); pick!(iu, ni); pick!(it, nc)
        if lrad == 1
            pick!(ie, nc); pick!(iff, ni)
            smax = max(abs(dx[ir]), abs(dx[im]), abs(dx[id]), abs(dx[it]), abs(dx[ie])) + 1.0e-30
        else
            smax = max(abs(dx[ir]), abs(dx[im]), abs(dx[id]), abs(dx[it])) + 1.0e-30
        end
    elseif lrad == 1
        ern, ero, frn, fro, frnom = vf(:ern), vf(:ero), vf(:frn), vf(:fro), vf(:frnom)
        @inbounds for k in a:b+1
            sx[k, it] = (tn[k] - to[k]) / to[k]
            sx[k, ie] = (ern[k] - ero[k]) / ero[k]
            sx[k, iff] = (frn[k] - fro[k]) / frnom[k]
        end
        pick!(it, nc); pick!(ie, nc); pick!(iff, ni)
        smax = max(abs(dx[it]), abs(dx[ie])) + 1.0e-30
    else
        error("timstp: unsupported lhydr/lrad")
    end
    s!(:smax, smax)
    x = gf(:stol) / smax
    phi1 = x > 1.0 ? sqrt(x) : x^2
    phi2 = max(0.3, min(3.0, phi1))
    tfac = max(0.1, min(10.0, sqrt(gf(:tfac) * phi2)))
    dt0 = gf(:dtime); dtn = tfac * dt0
    if DT_DYN[] > 0 && gf(:cgrav) > 0
        G4π = gf(:cgrav) * 4π; rn, xmn = vf(:rn), vf(:xmn); tdyn = Inf
        @inbounds for k in a:b+1
            (rn[k] > 0 && xmn[k] > 0) && (tdyn = min(tdyn, sqrt(rn[k]^3 / (G4π * xmn[k]))))
        end
        dtn = min(dtn, DT_DYN[] * tdyn); tfac = dtn / dt0
    end
    if DT_RULE[] !== nothing
        dtn = DT_RULE[](dt0); tfac = dtn / dt0
    end
    for h in DT_HOOKS                      # S4: material time-step criteria (composition change, ...): h() -> dt cap [s]
        cap = h()
        cap < dtn && (dtn = max(cap, 1e-3 * dt0); tfac = dtn / dt0)
    end
    s!(:tfac, tfac)
    s!(:dtime, dtn)
    nothing
end

# ------------------------------------------------------------------ update (updateh.f / updaterh.f)
"""
Positivity map of the relative Newton correction δ of a strictly positive unknown: ψ(δ) = 1 + δ for δ ≥ −1/2 and ½ e^{2δ+1} below. It is C¹ at −1/2 (value ½, slope 1) and at 0 equals
TITAN's x(1 + δ) exactly, so every iteration with corrections above −50 % (and all growth, however large: an equation linear in the unknown, such as E_r, is solved exactly by one step of any size)
is unchanged, and ψ > 0 for every δ, where 1 + δ ≤ 0 gave the negative ρ, E_r and DomainErrors of the core-formation phase. (The pure e^δ for δ < 0 changed the step count of SOD by +15 %: strong
rarefaction iterations with δ ~ −0.3.) `psiinv(y)`: the δ with ψ(δ) = y for y ≤ 1.
"""
@inline posfac(δ) = δ >= -0.5 ? 1.0 + δ : 0.5 * exp(2δ + 1)
@inline psiinv(y) = y >= 0.5 ? y - 1 : (log(2y) - 1) / 2
"""
update!(; eos!, opac!): apply the Newton correction and refresh all derived and
time-centred quantities. `eos!`/`opac!` default to the routines installed in the
driver (Fortran via ccall, or the Julia hooks).
"""
function update!(; eos! = () -> TD.EOS[](), opac! = () -> TD.OPAC[]())
    a, b = gi(:ngrs), gi(:ngre); lrad = gi(:lrad) == 1
    gi(:lhydr) == 1 && gi(:ltur) == 0 || error("update!: only lhydr=1, ltur=0 ported")
    rhs = vm(:rhs)
    ir, im, id, iu, it, ie, iff = (gi(s) for s in (:ir, :im, :id, :iu, :it, :ie, :if))
    rn, xmen, un, dn, tn, unom = (vf(s) for s in (:rn, :xmen, :un, :dn, :tn, :unom))
    ern, frn, frnom = vf(:ern), vf(:frn), vf(:frnom)
    mu = gi(:mu); mup1 = gi(:mup1); mum1 = gi(:mum1)
    xmup1, rxm1 = gf(:xmup1), gf(:rxm1)
    @inbounds for k in a:b+1
        rn[k] = (1.0 + rhs[ir, k]) * rn[k]
        isempty(TD.XMINT[]) && (xmen[k] = (1.0 + rhs[im, k]) * xmen[k])      # (XMINT: x_me is not an unknown)
        un[k] = un[k] + rhs[iu, k] * unom[k]
        lrad && (frn[k] = frn[k] + rhs[iff, k] * frnom[k])
    end
    @inbounds for k in a:b
        dn[k] *= posfac(rhs[id, k])          # (ρ, T, E_r are positive: x ← x ψ(δ), see `posfac`)
        tn[k] *= posfac(rhs[it, k])
        lrad && (ern[k] *= posfac(rhs[ie, k]))
    end
    CPLH[] === nothing || CPLH[].update(rhs, a, b)
    _ghost_and_derived!(:update, eos!, opac!)
end

"Eddington-factor routine called by peq and by every update. [Fortran until ported]"
const EDDFAC = Ref{Function}(() -> TD.fcall(:eddfac_))


"NWFREEZE (diagnostic): subset of f,g,h,hx,fx,gx,tie (the closure quantities eddfac! writes) held at their values from before each update!."
const NWFREEZE = Ref(String[])
function nw_freeze_save()
    fr = NWFREEZE[]; fe = vf(:fedd)
    (; f = "f" in fr ? copy(fe) : nothing, g = "g" in fr ? gf(:geddr) : nothing, h = "h" in fr ? copy(TD.HEDD) : nothing, hx = "hx" in fr ? copy(TD.HXEDD) : nothing,
       fx = "fx" in fr ? copy(TD.FXEDD) : nothing, gx = "gx" in fr ? TD.GXEDD[] : nothing, tie = "tie" in fr ? copy(TD.TIEW) : nothing)
end
function nw_freeze_restore(s)
    s.f === nothing || copyto!(vf(:fedd), s.f)
    s.g === nothing || s!(:geddr, s.g)
    for (a, b) in ((s.h, TD.HEDD), (s.hx, TD.HXEDD), (s.fx, TD.FXEDD), (s.tie, TD.TIEW))
        a === nothing && continue
        length(b) == length(a) ? copyto!(b, a) : (resize!(b, length(a)); copyto!(b, a))
    end
    s.gx === nothing || (TD.GXEDD[] = s.gx)
    nothing
end
"Optional velocity-scale floor (in units of local c_s) for unom when CPLH is active (0.0 = bit-identical TITAN default; 1e-2 recommended for static u=0 stars with TDC)."
const UNOM_FLOOR = Ref(0.0)
"""
Shared tail of update{h,rh} and peq{h,rh}: ghost-zone boundary values, geometry, EOS/opacity,
Eddington factors and time-centred / zeroed arrays. `mode` ∈ (:update, :peq) selects the few
places where the Fortran routines differ (eddfac call, plfn operation order, extra zeroing).
"""
function _ghost_and_derived!(mode::Symbol, eos!, opac!)
    a, b = gi(:ngrs), gi(:ngre); lrad = gi(:lrad) == 1
    rn, xmen, un, dn, tn, unom = (vf(s) for s in (:rn, :xmen, :un, :dn, :tn, :unom))
    ern, frn, frnom = vf(:ern), vf(:frn), vf(:frnom)
    mu = gi(:mu); mup1 = gi(:mup1); mum1 = gi(:mum1)
    xmup1, rxm1 = gf(:xmup1), gf(:rxm1)
    leibc, llibc, lribc = gi(:leibc), gi(:llibc), gi(:lribc)
    leobc, llobc, lrobc = gi(:leobc), gi(:llobc), gi(:lrobc)
    # ---- inner boundary
    k = a - 1
    if leibc == 1
        tn[k] = tn[k+1]; dn[k] = dn[k+1]
        rn[k] = rn[k+1] * 2.0 - rn[k+2]; xmen[k] = xmen[k+1] * 2.0 - xmen[k+2]; un[k] = -un[k+2]
    end
    if leibc == 2
        tn[k] = gf(:tl); dn[k] = gf(:dl); rn[k] = rn[k+1] - gf(:delrl)
        xmen[k] = xmen[k+1] + gf(:dl) * rxm1 * (rn[k+1]^mup1 - rn[k]^mup1); un[k] = gf(:ul)
    end
    if llibc == 1
        tn[k] = tn[k+1]; dn[k] = dn[k+1]
        rn[k] = rpow(rn[k+1]^mup1 - xmup1 * gf(:delml) / dn[k], rxm1)
        xmen[k] = xmen[k+1] + gf(:delml); un[k] = un[k+1]
    end
    if lrad
        ern[k] = ern[k+1]
        lribc == 1 && (frn[k] = +frn[k+1])
        lribc == 2 && (frn[k] = -frn[k+2])
        lribc == 3 && (frn[k] = frn[k+1] * (rn[k+1] / rn[k])^mu)
    end
    # ---- outer boundary
    k = b + 1
    if leobc == 1
        tn[k] = tn[k-1]; tn[k+1] = tn[k]; dn[k] = dn[k-1]; dn[k+1] = dn[k]
        rn[k+1] = rn[k] * 2.0 - rn[k-1]; xmen[k+1] = xmen[k] * 2.0 - xmen[k-1]; un[k+1] = -un[k-1]
    end
    if leobc == 2
        tr, dr = gf(:tr), gf(:dr)
        tn[k] = tr; tn[k+1] = tr; dn[k] = dr; dn[k+1] = dr
        rn[k+1] = rn[k] + gf(:delrr); xmen[k+1] = xmen[k] - dr * rxm1 * (rn[k+1]^mup1 - rn[k]^mup1); un[k+1] = gf(:ur)
    end
    if leobc == 3
        tn[k] = tn[k-1]; tn[k+1] = tn[k]; dn[k] = dn[k-1]; dn[k+1] = dn[k]
        rn[k+1] = rn[k] + gf(:delrr); xmen[k+1] = xmen[k] - dn[k] * rxm1 * (rn[k+1]^mup1 - rn[k]^mup1); un[k+1] = un[k]
    end
    if llobc > 0
        tn[k] = tn[k-1]; tn[k+1] = tn[k]; dn[k] = dn[k-1]; dn[k+1] = dn[k]
        rn[k+1] = rpow(rn[k]^mup1 + xmup1 * gf(:delmr) / dn[k], rxm1); xmen[k+1] = xmen[k] - gf(:delmr); un[k+1] = un[k]
    end
    if lrad
        lrobc == 1 && (ern[k] = ern[k-1]; ern[k+1] = ern[k]; frn[k+1] = +frn[k])
        lrobc == 2 && (ern[k] = ern[k-1]; ern[k+1] = ern[k-2]; frn[k+1] = -frn[k-1])
        lrobc == 3 && (ern[k] = ern[k-1]; ern[k+1] = ern[k]; frn[k+1] = frn[k] * (rn[k] / rn[k+1])^mu)
    end
    # ---- geometry
    rmun, rmup1n, rmum1n, xmn, dvoln = (vf(s) for s in (:rmun, :rmup1n, :rmum1n, :xmn, :dvoln))
    xmtot = gf(:xmtot)
    @inbounds for k in a-1:b+2
        rmun[k] = rn[k]^mu; rmup1n[k] = rn[k]^mup1; rmum1n[k] = rn[k]^mum1; xmn[k] = xmtot - xmen[k]
    end
    @inbounds for k in a-1:b+1; dvoln[k] = (rmup1n[k+1] - rmup1n[k]) / xmup1; end
    eos!()
    egn = vf(:egn)
    if lrad
        opac!()
        egrn, plfn, dplf, chifn, avchin = (vf(s) for s in (:egrn, :plfn, :dplfdltn, :chifn, :avchin))
        csigr, cpi = gf(:csigr), gf(:cpi)
        @inbounds for k in a-1:b+2
            egrn[k] = egn[k] + (ern[k] / dn[k])
            plfn[k] = mode === :peq ? csigr / cpi * tn[k]^4 : csigr * tn[k]^4 / cpi
            dplf[k] = 4.0 * plfn[k]
        end
        @inbounds for k in a:b+1; avchin[k] = 2.0 / (1.0 / chifn[k-1] + 1.0 / chifn[k]); end
        # The closure is recomputed from the iterate in every update (f, g, h of the Newton iterate; no lagged closure, docs §45.1)
        if mode === :update && !isempty(NWFREEZE[])          # (NWFREEZE, diagnostic, default off) the named closure quantities keep the values they had before this update
            sv_ = nw_freeze_save()
            EDDFAC[]()
            nw_freeze_restore(sv_)
        else
            EDDFAC[]()
        end
    end
    mode === :refresh && return nothing        # (peq!'s refresh of the end-of-step state: no time-centred quantities, drdt/dmdt/urel stay those of the last step for predict!)
    # ---- time-centred quantities
    θ = gf(:thet); dt = gf(:dtime)
    r, u, xm, xme, drdt, dmdt, urel, rmu, rmup1, rmum1 =
        (vf(s) for s in (:r, :u, :xm, :xme, :drdt, :dmdt, :urel, :rmu, :rmup1, :rmum1))
    ro, uo, xmo, xmeo = vf(:ro), vf(:uo), vf(:xmo), vf(:xmeo)
    fr, fro = vf(:fr), vf(:fro)
    asn = vf(:asn)
    @inbounds for k in a-1:b+2
        r[k] = θ * rn[k] + (1.0 - θ) * ro[k]
        u[k] = θ * un[k] + (1.0 - θ) * uo[k]
        xm[k] = θ * xmn[k] + (1.0 - θ) * xmo[k]
        xme[k] = θ * xmen[k] + (1.0 - θ) * xmeo[k]
        lrad && (fr[k] = θ * frn[k] + (1.0 - θ) * fro[k])
        dmdt[k] = -(xmen[k] - xmeo[k]) / dt
        drdt[k] = (rn[k] - ro[k]) / dt
        urel[k] = u[k] - drdt[k]
        rmu[k] = r[k]^mu; rmup1[k] = r[k]^mup1; rmum1[k] = r[k]^mum1
        if lrad
            frnom[k] = abs(frn[k]) + 1.0e-30           # (the Teff/xlum choice is overwritten in the Fortran too)
            uf = UNOM_FLOOR[]
            unom[k] = (uf > 0.0 && CPLH[] !== nothing) ? max(abs(un[k]), uf * max(asn[clamp(k, a, b)], 1.0)) : (abs(un[k]) + 1.0e-30)
        else
            unom[k] = max(abs(un[k]), 1.0)
        end
    end
    d, t, eg, pg, as_, dvol = (vf(s) for s in (:d, :t, :eg, :pg, :as, :dvol))
    do_, to, ego, pgn, pgo, asn, aso = (vf(s) for s in (:do, :to, :ego, :pgn, :pgo, :asn, :aso))
    @inbounds for k in a-1:b+1
        d[k] = θ * dn[k] + (1.0 - θ) * do_[k]
        t[k] = θ * tn[k] + (1.0 - θ) * to[k]
        eg[k] = θ * egn[k] + (1.0 - θ) * ego[k]
        pg[k] = θ * pgn[k] + (1.0 - θ) * pgo[k]
        as_[k] = θ * asn[k] + (1.0 - θ) * aso[k]
        dvol[k] = (rmup1[k+1] - rmup1[k]) / xmup1
    end
    if lrad
        for (c, n, o) in ((:er, :ern, :ero), (:egr, :egrn, :egro), (:chif, :chifn, :chifo), (:xke, :xken, :xkeo),
                          (:xkp, :xkpn, :xkpo), (:plf, :plfn, :plfo))
            cc, nn, oo = vf(c), vf(n), vf(o)
            @inbounds for k in a-1:b+1; cc[k] = θ * nn[k] + (1.0 - θ) * oo[k]; end
        end
        chif, avchi = vf(:chif), vf(:avchi)
        @inbounds for k in a:b+1; avchi[k] = 2.0 / (1.0 / chif[k-1] + 1.0 / chif[k]); end
    end
    # ---- zeroed / aliased arrays (turbulence and, for pure hydro, radiation)
    rng = a-1:b+2
    zero!(s) = (view(vf(s), rng) .= 0.0)
    foreach(zero!, (:eto, :et, :etn, :etso, :etb, :etsn))
    mode === :peq && foreach(zero!, (:egto, :egt, :egtn, :egtso, :egtb, :egtsn))
    if lrad
        foreach(zero!, (:egso, :egb, :egsn))
    else
        foreach(zero!, (:ero, :er, :ern, :erso, :erb, :ersn))
        view(vf(:egro), rng) .= view(vf(:ego), rng); view(vf(:egr), rng) .= view(vf(:eg), rng)
        view(vf(:egrn), rng) .= view(vf(:egn), rng)
        foreach(zero!, (:egrso, :egrb, :egrsn))
    end
    view(vf(:egrto), rng) .= view(vf(:egro), rng); view(vf(:egrt), rng) .= view(vf(:egr), rng)
    view(vf(:egrtn), rng) .= view(vf(:egrn), rng)
    foreach(zero!, (:egrtso, :egrtb, :egrtsn))
    if !lrad
        foreach(zero!, (:fro, :fr, :frn, :frso, :frb, :frsn, :chifo, :chif, :chifn, :avchio, :avchi, :avchin,
                        :xkeo, :xke, :xken, :xkpo, :xkp, :xkpn, :plfo, :plf, :plfn, :fedd, :frnom))
        mode === :peq && foreach(zero!, (:xneo, :xne, :xnen))
    end
    view(vf(:bri), rng) .= view(unom, rng)
    nothing
end

# ------------------------------------------------------------------ peq (peq.f → peqh.f / peqrh.f)
const PEQ_OLD1 = ((:to, :tn), (:do, :dn), (:ro, :rn), (:rmuo, :rmun), (:rmup1o, :rmup1n), (:rmum1o, :rmum1n),
                  (:dvolo, :dvoln), (:xmeo, :xmen), (:xmo, :xmn), (:uo, :un), (:ego, :egn), (:drdto, :drdt),
                  (:dmdto, :dmdt), (:urelo, :urel), (:xnto, :xnt))
const PEQ_OLD2_H  = ((:dso, :dsn), (:uso, :usn), (:pgo, :pgn), (:aso, :asn), (:egso, :egsn))
const PEQ_OLD2_RH = ((:dso, :dsn), (:uso, :usn), (:pgo, :pgn), (:aso, :asn), (:erso, :ersn), (:egso, :egsn),
                     (:egro, :egrn), (:egrso, :egrsn), (:chifo, :chifn), (:frso, :frsn), (:xkeo, :xken),
                     (:xkpo, :xkpn), (:xneo, :xnen), (:plfo, :plfn))

"S5: `PEQ_HOOK[] = f()` is called by `peq!` after new → old and before the extrapolation of the grid, i.e. with the end-of-last-step state in both the old and the new arrays; it may overwrite new arrays to improve the Newton initial guess (see StarMaterial.install_state_predictor!)."
const PEQ_HOOK = Ref{Any}(nothing)
"S5: Lagrangian (lgrid = 3) runs: set ρ_new = ρ_old ΔV_old/ΔV_new after the grid extrapolation of `predict!`, i.e. start Newton with the continuity rows satisfied."
const PRED_LAGRHO = Ref(false)
"Prepare a time step (peq{h,rh}): new → old, extrapolate r and m, boundary values, derived quantities."
function peq!(; eos! = () -> TD.EOS[](), opac! = () -> TD.OPAC[]())
    a, b = gi(:ngrs), gi(:ngre); lrad = gi(:lrad) == 1
    gi(:lhydr) == 1 && gi(:ltur) == 0 || error("peq!: only lhydr=1, ltur=0 ported")
    # ---- refresh the derived arrays of the end-of-step state with THIS step's held inputs (material composition, non-LTE factors NLOST, species, closure), so that the old level
    #      copied below is what the residual's own functions give for the old state: the post-step chemistry (PopIIIMaterial.chem_core!, cpl_prepare!) changes those inputs between
    #      the last update! of a step and the first residual of the next, and the stored opacities were up to 40 % off (STAGECONS item 8). Idempotent where nothing is held.
    _ghost_and_derived!(:refresh, eos!, opac!)
    # ---- replace old by new
    s!(:timeo, gf(:timen)); s!(:timen, gf(:timeo) + gf(:dtime))
    for (o, n) in ((:teso, :tes), (:tewo, :tew), (:telo, :tel), (:teqo, :teq)); s!(o, gf(n)); end
    for (o, n) in PEQ_OLD1; copyto!(view(vf(o), a-1:b+2), view(vf(n), a-1:b+2)); end
    lrad && for (o, n) in ((:ero, :ern), (:fro, :frn)); copyto!(view(vf(o), a-1:b+2), view(vf(n), a-1:b+2)); end
    for (o, n) in (lrad ? PEQ_OLD2_RH : PEQ_OLD2_H); copyto!(view(vf(o), a-1:b+1), view(vf(n), a-1:b+1)); end
    lrad && copyto!(view(vf(:avchio), a:b+1), view(vf(:avchin), a:b+1))
    lrad && (vf(:egro)[b+2] = vf(:egrn)[b+2])      # (the old limiter slope at the last face reads egro[b+2], as the new level did when this state was new; TitanResidFast.oldslope!)
    TD.CSENS.valid = false                         # refresh closure sensitivities once per step at the first matgen!
    CPLH[] === nothing || CPLH[].newstep()
    PEQ_HOOK[] === nothing || PEQ_HOOK[]()
    predict!(; eos!, opac!)
end

"""
`xme_fixed!(x, lo, hi)`: x_me of a grid with fixed interior masses (`TD.XMINT`, lgrid = 3: the shells keep their mass): x[k] = x_mtot − XMINT[k], the very relation
of `update!` (xmn = x_mtot − x_me) read the other way. x_me is then not extrapolated, not combined by TR-BDF2 and has no rate (dm/dt ≡ 0), and is monotone because XMINT is.
"""
function xme_fixed!(x::Vector{Float64}, lo::Int, hi::Int)
    xi = TD.XMINT[]; xmt = gf(:xmtot)
    @inbounds for k in lo:hi; x[k] = xmt - xi[k]; end
    x
end

"""
Second half of peq: the initial guess of a Newton solve for the time level `timeo + dtime` from the old state: radii and
mass coordinates extrapolated with the grid velocities (rn = ro + drdt·dt, with TITAN's halving of dtime when the grid
would become non-monotonic), boundary values, ghost zones, derived and time-centred quantities. Needs the old arrays
(ro, xmeo, ...) and drdt, dmdt to be set. `halve = false` (TR-BDF2 stages, whose dtime is tied to the stage) halves only
the extrapolation interval and leaves dtime and timen alone; `dtscale` scales the extrapolation interval (γ for the
TR stage of a step of size dtime).
"""
function predict!(; eos! = () -> TD.EOS[](), opac! = () -> TD.OPAC[](), halve::Bool = true, dtscale::Float64 = 1.0)
    a, b = gi(:ngrs), gi(:ngre); lrad = gi(:lrad) == 1
    # ---- extrapolate radii and masses to the new time level (with TITAN's halving retry)
    rn, xmen, ro, xmeo, un = vf(:rn), vf(:xmen), vf(:ro), vf(:xmeo), vf(:un)
    drdt, dmdt = vf(:drdt), vf(:dmdt)
    mu = gi(:mu)
    leibc, llibc, leobc, llobc = gi(:leibc), gi(:llibc), gi(:leobc), gi(:llobc)
    jext = 1; nnext = gi(:next); s!(:jext, jext); dtfac = 1.0
    lagm = !isempty(TD.XMINT[])          # fixed interior masses: x_me = x_mtot − XMINT, no extrapolation of it (`xme_fixed!`)
    while true
        leibc > 0 && (drdt[a] = 0.0)
        leibc > 0 && (dmdt[a] = -rn[a]^mu * gf(:phil0))
        leobc > 0 && (drdt[b+1] = 0.0)
        leobc < 3 && (dmdt[b+1] = -rn[b+1]^mu * gf(:phir0))
        llibc > 0 && (drdt[a] = un[a]; dmdt[a] = 0.0)
        llobc > 0 && (drdt[b+1] = un[b+1]; dmdt[b+1] = 0.0)
        dt = gf(:dtime) * dtscale * dtfac
        if EXTRAP_FRAC[] < Inf
            @inbounds for k in a:b+1
                wl = k > a ? ro[k] - ro[k-1] : Inf; wr = k <= b ? ro[k+1] - ro[k] : Inf; w = min(wl, wr)
                v = abs(drdt[k]); dtk = (v > 0 && w > 0 && v * dt > EXTRAP_FRAC[] * w) ? EXTRAP_FRAC[] * w / v : dt
                rn[k] = ro[k] + drdt[k] * dtk
                lagm && continue
                wml = k > a ? xmeo[k-1] - xmeo[k] : Inf; wmr = k <= b ? xmeo[k] - xmeo[k+1] : Inf; wm = min(wml, wmr)
                vm = abs(dmdt[k]); dtm = (vm > 0 && wm > 0 && vm * dt > EXTRAP_FRAC[] * wm) ? EXTRAP_FRAC[] * wm / vm : dt
                xmen[k] = xmeo[k] - dmdt[k] * dtm
            end
        else
            # zone widths and zone masses extrapolated in log (positive by construction, equal to the linear extrapolation to first order in dt),
            # interfaces rebuilt by cumulative sums from the inner interface a, whose own (boundary) rate is extrapolated linearly
            rn[a] = ro[a] + drdt[a] * dt
            lagm || (xmen[a] = xmeo[a] - dmdt[a] * dt)
            @inbounds for k in a:b
                dr = ro[k+1] - ro[k]; dm = xmeo[k] - xmeo[k+1]
                rn[k+1] = rn[k] + dr * exp((drdt[k+1] - drdt[k]) / dr * dt)
                lagm || (xmen[k+1] = xmen[k] - dm * exp((dmdt[k] - dmdt[k+1]) / dm * dt))
            end
        end
        lagm && xme_fixed!(xmen, a, b + 1)
        mono = true
        @inbounds for k in a:b
            (rn[k+1] <= rn[k] || xmen[k+1] > xmen[k] * (1 + 100eps())) && (mono = false; break)
        end
        mono && break
        if STATIC_FALLBACK[]            # S4: quasi-static runs with dt ≫ zone crossing time: use the old grid as the initial guess
            @inbounds for k in a:b+1; rn[k] = ro[k]; xmen[k] = xmeo[k]; end
            break
        end
        if halve
            s!(:tfac, 0.5); s!(:dtime, 0.5 * gf(:dtime)); s!(:timen, gf(:timeo) + gf(:dtime))
        else
            dtfac *= 0.5
        end
        jext += 1; s!(:jext, jext)
        if jext > nnext
            kbad = findfirst(k -> rn[k+1] <= rn[k] || xmen[k+1] > xmen[k] * (1 + 100eps()), a:b)
            kb = kbad === nothing ? 0 : a + kbad - 1
            error("peq: grid extrapolation nonmonotonic after $nnext attempts (first bad interface $kb: ro $(ro[kb]) $(ro[kb+1]) rn $(rn[kb]) $(rn[kb+1]) drdt $(drdt[kb]) $(drdt[kb+1]) xmeo $(xmeo[kb]) $(xmeo[kb+1]) xmen $(xmen[kb]) $(xmen[kb+1]) dmdt $(dmdt[kb]) $(dmdt[kb+1]))")
        end
    end
    # ---- S5: Lagrangian grid: density consistent with the extrapolated radii (continuity row satisfied at the initial guess)
    if PRED_LAGRHO[] && gi(:lgrid) == 3
        dn_, do_, dvolo_ = vf(:dn), vf(:do), vf(:dvolo); mu1 = gi(:mu) + 1; xmup1 = gf(:xmup1)
        @inbounds for k in a:b
            dvn = (rn[k+1]^mu1 - rn[k]^mu1) / xmup1
            dvn > 0 && (dn_[k] = do_[k] * dvolo_[k] / dvn)
        end
    end
    # ---- boundary values of u and F
    leibc <= 2 && (un[a] = gf(:ul)); llibc == 1 && (un[a] = gf(:uextl))
    FREE_OUTER[] || (leobc <= 2 && (un[b+1] = gf(:ur)); llobc == 1 && (un[b+1] = gf(:uextr)))
    if lrad
        frn, ern = vf(:frn), vf(:ern)
        cpi, cc, csigr, xmu = gf(:cpi), gf(:cc), gf(:csigr), gf(:xmu)
        lribc, lrobc = gi(:lribc), gi(:lrobc)
        lribc == 1 && (frn[a] = +(2.0 * gf(:geddl) + 1.0) * cpi * gf(:xipl) - cc * gf(:geddl) * ern[a])
        lribc == 2 && (frn[a] = 0.0)
        lribc == 3 && (frn[a] = +csigr * gf(:teff)^4 * (1.0 - 0.5xmu) + 0.5 * gf(:xlum) * xmu / (4.0 * cpi * rn[a]^mu))
        lrobc == 1 && (frn[b+1] = -(2.0 * gf(:geddr) + 1.0) * cpi * gf(:ximr) + cc * gf(:geddr) * ern[b])
        lrobc == 2 && (frn[b+1] = 0.0)
        lrobc == 3 && (frn[b+1] = frn[b] * (rn[b] / rn[b+1])^mu)
    end
    _ghost_and_derived!(:peq, eos!, opac!)
    CPLH[] === nothing || !hasproperty(CPLH[], :predicted) || CPLH[].predicted()      # (MGROUPS: the group unknowns' scales at the state the Newton iteration starts from)
end

# ------------------------------------------------------------------ eddfac (eddfac.f, eddf.f, eddg.f)
"""
`FIX_EDDFAC_PLANAR[] = true` fixes a TITAN 1.2 bug in the planar (μ = 0) reflecting-inner-boundary
branch (lribc = 2): the return sweep `do 9 kp = ngre, ngrs, -1` uses the stale outer index k = ngre+1
instead of kp. Off by default (faithful translation). Not used by SUBC/SUPC, which are spherical.
"""
const FIX_EDDFAC_PLANAR = Ref(false)
# SWDIAG census ids of the formal solution, per group (TitanDriver.swg, group TD.SWGRP[]; 0 = grey); side 1 = condition true
const SW_BZY0 = TD.swreg_grp("bz_node_slope_zero"); const SW_BZLIM = TD.swreg_grp("bz_ctrl_limited"); const SW_CSCAT = TD.swreg_grp("cl_source_scat_branch")
const SW_RNI = TD.swreg_grp("ray_total<0_in"); const SW_RNO = TD.swreg_grp("ray_total<0_out")      # (counted, never clamped)
const SW_CFLO = TD.swreg_grp("cl_f<0_clamped"); const SW_CFHI = TD.swreg_grp("cl_f>1_clamped")
const SW_CHFIN = TD.swreg_grp("cl_h_nonfinite"); const SW_CHCL = TD.swreg_grp("cl_h_clamped")
const SW_CGLO = TD.swreg_grp("cl_g<0.5_clamped"); const SW_CGHI = TD.swreg_grp("cl_g>1_clamped")
"SWDIAG: the sides of the f closure at zone k from the numerator and denominator of K/J (excess moments), and the clamps to [0, 1]"
@inline function _swf(k, num, den)
    r = ForwardDiff.value(num) / ForwardDiff.value(den)
    TD.swg(SW_CFLO, k, r < 0); TD.swg(SW_CFHI, k, r > 1)
end
@inline function _swh(k, h)
    hv = ForwardDiff.value(h); TD.swg(SW_CHFIN, k, !isfinite(hv)); isfinite(hv) && TD.swg(SW_CHCL, k, abs(hv) > 1)
end
@inline function _swg(k, num, den)
    r = ForwardDiff.value(num) / ForwardDiff.value(den)
    TD.swg(SW_CGLO, k, r < 0.5); TD.swg(SW_CGHI, k, r > 1)
end

"eddf.f: accumulate the 0th and 2nd angular moments of xi over ang[1:n] into xmom0[k], xmom2[k]."
@inline function _eddf!(n, ang, xi, xmom0, xmom2, k)
    s0 = xmom0[k]; s2 = xmom2[k]
    @inbounds for i in 1:n-1
        a, b = ang[i], ang[i+1]; x, y = xi[i], xi[i+1]
        s0 += 0.5 * (x + y) * (b - a)
        s2 += (x * b - y * a) * (a^2 + a * b + b^2) / 3.0 + (y - x) * (a + b) * (a^2 + b^2) / 4.0
    end
    xmom0[k] = s0; xmom2[k] = s2
    nothing
end
"First moment of xi over ang[1:n] (the s1 of _eddg)."
@inline function _mom1(n, ang, xi)
    s1 = zero(eltype(xi))
    @inbounds for i in 1:n-1
        a, b = ang[i], ang[i+1]; x, y = xi[i], xi[i+1]
        s1 += (x * b - y * a) * (a + b) / 2.0 + (y - x) * (a^2 + a * b + b^2) / 3.0
    end
    s1
end
"eddg.f: first and zeroth moment of xi over ang[1:n] (s1, s0)."
@inline function _eddg_parts(n, ang, xi)
    s0 = zero(eltype(xi)); s1 = zero(eltype(xi))
    @inbounds for i in 1:n-1
        a, b = ang[i], ang[i+1]; x, y = xi[i], xi[i+1]
        s0 += 0.5 * (x + y) * (b - a)
        s1 += (x * b - y * a) * (a + b) / 2.0 + (y - x) * (a^2 + a * b + b^2) / 3.0
    end
    (s1, s0)
end
"eddg.f: first moment / zeroth moment of xi over ang[1:n] (g of the inner boundary)."
@inline function _eddg(n, ang, xi)
    s1, s0 = _eddg_parts(n, ang, xi)
    s1 / s0
end
"""
Quotient n/d for Duals. Where d² is a normal Float64 (d² ≥ floatmin) it is the stock quotient rule, `n / d`, bit for bit. Where d² underflows (the empty groups: d ~ 1e-198 .. 1e-214,
d² = 0 → 0/0 partials, docs §29.1) the partials are formed in units of the denominator, (∂n − q ∂d)/d with q = n/d, never d². The value is n/d in both ranges (bit-identical to before).
Same device as `mg_esurf` (MGRad.jl), whose quotient is evaluated in units of σ = max(|E|, |E_b|). The two forms are the same function (the exact derivative); only the arithmetic differs.
Non-Dual arguments: plain n/d.
"""
const QDON = Ref(false); const QDHITS = Ref(0)      # (diagnostic, MGC13DIR) number of times the underflow branch of `_qd` was taken since the last dump (racy under threads: a count, not a record)
@inline _qd(n, d) = n / d
@inline function _qd(n::ForwardDiff.Dual{Tg}, d::ForwardDiff.Dual{Tg}) where {Tg}
    dv = ForwardDiff.value(d)
    dv * dv >= floatmin(dv) && return n / d
    QDON[] && (QDHITS[] += 1)
    q = ForwardDiff.value(n) / dv
    ForwardDiff.Dual{Tg}(q, (ForwardDiff.partials(n) - q * ForwardDiff.partials(d)) / dv)
end
@inline function _qd(n::ForwardDiff.Dual{Tg}, d::Real) where {Tg}
    d * d >= floatmin(float(d)) && return n / d
    QDON[] && (QDHITS[] += 1)
    q = ForwardDiff.value(n) / d
    ForwardDiff.Dual{Tg}(q, ForwardDiff.partials(n) / d)
end
@inline function _qd(n::Real, d::ForwardDiff.Dual{Tg}) where {Tg}
    dv = ForwardDiff.value(d)
    dv * dv >= floatmin(dv) && return n / d
    QDON[] && (QDHITS[] += 1)
    q = n / dv
    ForwardDiff.Dual{Tg}(q, -q * ForwardDiff.partials(d) / dv)
end
"""
Outer-boundary factor g = num/den (`_qd`; no guard: a non-finite quotient is a non-finite iterate, which the Newton iteration rejects).
"""
@inline function _gout(num, den)
    _qd(num, den)
end
"g of the outer boundary from the formal solution (the non-bg branch: s1/s0)."
@inline function _eddgr(n, ang, xi)
    s1, s0 = _eddg_parts(n, ang, xi)
    _gout(s1, s0)
end
cvmgp(a, b, c) = c < 0.0 ? b : a
cvmgm(a, b, c) = c >= 0.0 ? b : a

"""
HPON[] (diagnostic, set by the MGROUPS group formal solutions; default false: nothing changes): eddfac! also stores at every interface k the
outgoing half moment H⁺_k = ½∫₀¹ I μ dμ of the outward sweep (the light leaving the layers inside r_k, whatever lies outside) in HPLUS
(excess over the background; the tangent ray of r_k itself is not in the quadrature).
"""

"""
Monotone quadratic Bezier source for the formal solution (de la Cruz Rodriguez & Piskunov 2013, ApJ 764, 33, "DELO-Bezier", arXiv:1212.2737; equation numbers are the paper's).
The nodes are the zone-centre source values S_k = sf[k] at the abscissae tau_c(k) of the zone centres, so the node spacing is h_k = (dtau_k + dtau_{k+1})/2. On the interval (k, k+1) the source is
  S(u) = (1-u)^2 S_k + u^2 S_{k+1} + 2u(1-u) C_k                                                     (Eq. 7)
with C_k = (C0_k + C1_k)/2 (Eq. 10), C0_k = S_k + h_k/2 y'_k (Eq. 8), C1_k = S_{k+1} - h_k/2 y'_{k+1} (Eq. 9). The node derivative is the weighted harmonic mean (Fritsch & Butland 1984)
  y'_k = d_- d_+ / (alpha d_+ + (1-alpha) d_-) if d_- d_+ > 0, else 0,  alpha = (1 + h_k/(h_k + h_{k-1}))/3,  d_+ = (S_{k+1}-S_k)/h_k,  d_- = (S_k-S_{k-1})/h_{k-1}   (Eqs. 11-14)
(written as d_- d_+/(alpha d_+ + (1-alpha) d_-) = d_- * [d_+/(alpha d_+ + (1-alpha) d_-)], the bracket in `_qd`, so that nothing underflows for the tiny sources of the empty groups). At the end nodes only one
control point exists: the first interval uses C1 only and the last C0 only (paper, Sec. 4.1: "for the top point only one approximation for the control point is available"), and the half zones outside the
outermost nodes carry the end node value (y' = 0 there: no two-sided estimate, the paper's rule for Eq. 14). "Rare cases of minor overshooting are suppressed by forcing min(S_k,S_{k+1}) <= C_k <= max(S_k,S_{k+1})"
(paper, Sec. 6, text after Eq. 31); that limit is a switch, census `bz_ctrl_limited`. S then stays between its neighbouring node values, hence non-negative where they are.
The zone interface between k and k+1 lies at u = dtau_k/(dtau_k + dtau_{k+1}); the half-zone layers of the ray sweeps are the sub-segments of the interval Beziers on either side of the nodes (de Casteljau:
[0,t] has control (1-t)S_k + t C_k, [t,1] has (1-t)C_k + t S_{k+1}), each again a quadratic Bezier with its own control point `cl[l]`. Layer l = 2(k-a)+1 is the inner half of zone k, l+1 the outer half.
"""
const BZA = (0.0, 1 / 3, -1 / 12, 1 / 60, -1 / 360, 1 / 2520, -1 / 20160, 1 / 181440, -1 / 1814400, 1 / 19958400, -1 / 239500800, 1 / 3113510400, -1 / 43589145600, 1 / 653837184000, -1 / 10461394944000, 1 / 177843714048000)
const BZB = (0.0, 1 / 3, -1 / 4, 1 / 10, -1 / 36, 1 / 168, -1 / 960, 1 / 6480, -1 / 50400, 1 / 443520, -1 / 4354560, 1 / 47174400, -1 / 558835200, 1 / 7185024000, -1 / 99632332800, 1 / 1482030950400)
const BZG = (0.0, 1 / 3, -1 / 6, 1 / 20, -1 / 90, 1 / 504, -1 / 3360, 1 / 25920, -1 / 226800, 1 / 2217600, -1 / 23950080, 1 / 283046400, -1 / 3632428800, 1 / 50295168000, -1 / 747242496000, 1 / 11856247603200)
"""
Integration coefficients of the quadratic Bezier source over a layer of optical depth d, along a ray, the paper's Eq. 19 coefficients (alpha, beta, gamma; the page after Eq. 19):
I_exit = I_entry e^-d + alpha S_exit + beta S_entry + gamma C, with alpha = (2 + d^2 - 2d - 2e^-d)/d^2, beta = (2 - (2 + 2d + d^2) e^-d)/d^2, gamma = (2d - 4 + (2d + 4) e^-d)/d^2
(alpha + beta + gamma = 1 - e^-d). For d < 1/2 the Taylor series of Appendix B (the first three terms are the paper's, to d^15 here; truncation < 1e-18) replaces the closed forms, which cancel to d^3/3 of O(1) terms.
Returns (e^-d, alpha, beta, gamma).
"""
@inline function _bzcoef(d)
    ex = exp(-d)
    d < 0.5 && return (ex, evalpoly(d, BZA), evalpoly(d, BZB), evalpoly(d, BZG))
    d2 = d * d
    (ex, (2 + d2 - 2d - 2ex) / d2, (2 - (2 + 2d + d2) * ex) / d2, (2d - 4 + (2d + 4) * ex) / d2)
end
@inline _bzv(x) = ForwardDiff.value(x)
"Node derivative y'_k (Eqs. 11-14), a < k < b."
@inline function _bzyp(sf, dtau, k)
    hm = 0.5 * (dtau[k-1] + dtau[k]); hp = 0.5 * (dtau[k] + dtau[k+1])
    dm = (sf[k] - sf[k-1]) / hm; dp = (sf[k+1] - sf[k]) / hp                       # (13), (12)
    ((_bzv(dm) > 0 && _bzv(dp) > 0) || (_bzv(dm) < 0 && _bzv(dp) < 0)) || return zero(dm)
    al = (1 + hp / (hp + hm)) / 3                                                   # (11)
    dm * _qd(dp, al * dp + (1 - al) * dm)                                           # (14)
end
"The layer sources (sl, cl, sr per half-zone layer, see `_bzcoef` docs above) from the zone-centre sources sf and optical depths dtau of zones a:b."
function bezier_layers!(sl, sr, cl, sf, dtau, a, b)
    swon = TD.SWON[]
    if swon
        @inbounds for k in a+1:b-1
            hm = 0.5 * (dtau[k-1] + dtau[k]); hp = 0.5 * (dtau[k] + dtau[k+1])
            dm = (sf[k] - sf[k-1]) / hm; dp = (sf[k+1] - sf[k]) / hp
            TD.swg(SW_BZY0, k, !((_bzv(dm) > 0 && _bzv(dp) > 0) || (_bzv(dm) < 0 && _bzv(dp) < 0)))
        end
    end
    @inbounds for i in a:b-1
        hi = 0.5 * (dtau[i] + dtau[i+1]); Si = sf[i]; Sj = sf[i+1]
        c = if i > a && i + 1 < b
            0.5 * ((Si + 0.5 * hi * _bzyp(sf, dtau, i)) + (Sj - 0.5 * hi * _bzyp(sf, dtau, i + 1)))      # (8), (9), (10)
        elseif i > a
            Si + 0.5 * hi * _bzyp(sf, dtau, i)                                                           # C0 only
        elseif i + 1 < b
            Sj - 0.5 * hi * _bzyp(sf, dtau, i + 1)                                                       # C1 only
        else
            0.5 * (Si + Sj)
        end
        lo, up = _bzv(Si) <= _bzv(Sj) ? (Si, Sj) : (Sj, Si)
        swon && TD.swg(SW_BZLIM, i, _bzv(c) < _bzv(lo) || _bzv(c) > _bzv(up))
        c = _bzv(c) < _bzv(lo) ? lo : (_bzv(c) > _bzv(up) ? up : c)
        t = dtau[i] / (dtau[i] + dtau[i+1]); u = 1 - t
        Bt = u * u * Si + 2 * t * u * c + t * t * Sj; Q = u * Si + t * c; R = u * c + t * Sj
        li = 2 * (i - a) + 1
        sl[li+1] = Si; cl[li+1] = Q; sr[li+1] = Bt
        sl[li+2] = Bt; cl[li+2] = R; sr[li+2] = Sj
    end
    lmax = 2 * (b - a + 1) + 1
    sl[1] = sf[a]; cl[1] = sf[a]; sr[1] = sf[a]
    sl[lmax-1] = sf[b]; cl[lmax-1] = sf[b]; sr[lmax-1] = sf[b]
    nothing
end
const HPON = Ref(false); const HPLUS = Float64[]
"""
Ray geometry sqrt(r² − p²) and sqrt(1 − p²/r²) of the formal solutions (eddfac!, eddfac_dual, the sensitivity sweeps). The radii are those of the
Newton iterate: where two interfaces have crossed (r_{k+1} ≤ r_k, a non-physical iterate; a tangent ray p = r_k then lies outside the next
shell) the argument is negative and the geometry is undefined. It returns NaN there (as TDC._sqrtd, Stage 4), so f, g and h are non-finite
and the Newton iteration rejects the iterate (dt is reduced by the step control) instead of throwing a DomainError. Identical for x ≥ 0 and for a NaN (bits included).
"""
@inline _sqrtdom(x) = x < 0 ? x * NaN : sqrt(x)
"Eddington factors f = K/J and boundary factors g from a formal solution (eddfac.f)."
function eddfac!()
    a, b = gi(:ngrs), gi(:ngre); fedd = vf(:fedd)
    if gi(:ltran) > 1
        view(fedd, a-1:b+2) .= 1.0 / 3.0; s!(:geddl, 0.5); s!(:geddr, 0.5); return nothing
    end
    mu = gi(:mu)
    sf, dtau, dsf, bsf, asf = vf(:sf), vf(:dtau), vf(:dsf), vf(:bsf), vf(:asf)
    chifn, dn, xnen, plfn, ern, frn, rn = vf(:chifn), vf(:dn), vf(:xnen), vf(:plfn), vf(:ern), vf(:frn), vf(:rn)
    xim, xip, xi0, ang = vf(:xim), vf(:xip), vf(:xi0), vf(:ang)
    xmom0, xmom2 = vf(:xmom0), vf(:xmom2)
    csige, cc, cpi, eps = gf(:csige), gf(:cc), gf(:cpi), gf(:epsedf)
    nang = gi(:nang); lribc, lrobc = gi(:lribc), gi(:lrobc)
    xkpn = vf(:xkpn); matsrc = TD.EDD_MATERIAL_SOURCE[]
    source!(k) = (TD.SWON[] && TD.swg(SW_CSCAT, k, matsrc && EDD_SCATTER[] && chifn[k] * dn[k] > xkpn[k] * dn[k] + csige * xnen[k]); sf[k] = matsrc ?
                      (EDD_SCATTER[] && chifn[k] * dn[k] > xkpn[k] * dn[k] + csige * xnen[k] ?
                       (xkpn[k] * plfn[k] + (chifn[k] - xkpn[k]) * ern[k] * cc / (4.0 * cpi)) / chifn[k] :
                       (xkpn[k] * dn[k] * plfn[k] + csige * xnen[k] * ern[k] * cc / (4.0 * cpi)) / (xkpn[k] * dn[k] + csige * xnen[k])) :
                      ((chifn[k] * dn[k] - csige * xnen[k]) * plfn[k] + csige * xnen[k] * ern[k] * cc / (4.0 * cpi)) /
                          (chifn[k] * dn[k]);
                  dtau[k] = chifn[k] * dn[k] * (rn[k+1] - rn[k]))
    function slopes!(withasf)      # (planar mu = 0 only: TITAN's own harmonic slope, kept for the Fortran-parity planar benchmarks; the spherical solution uses `bezier_layers!`)
        @inbounds for k in a:b-1; dsf[k] = sf[k] - sf[k+1]; end
        @inbounds for k in a+1:b-1
            dxm = 0.5 * (dtau[k-1] + dtau[k]); dxp = 0.5 * (dtau[k] + dtau[k+1])
            sm = dxm * dsf[k] + dxp * dsf[k-1]; prod = dsf[k-1] * dsf[k]
            denom = cvmgm(sm - eps, sm + eps, sm)
            bsf[k] = cvmgp(2.0 * prod / denom, 0.0, prod)
            withasf && (asf[k] = sf[k] - 0.5 * dtau[k] * bsf[k])
        end
        bsf[a] = bsf[a+1]; bsf[b] = bsf[b-1]
    end
    if mu == 0
        for k in a:b; source!(k); end
        slopes!(true)
        asf[a] = sf[a] - 0.5 * dtau[a] * bsf[a]; asf[b] = sf[b] - 0.5 * dtau[b] * bsf[b]
        if lribc == 2
            cjk, ejk, sjk = vf(:cjk), vf(:ejk), vf(:sjk)
            for j in 2:nang; cjk[j] = 0.0; ejk[j] = -1.0; sjk[j] = 0.0; end
            for k in a:b, j in 2:nang
                dt = dtau[k] / ang[j]; ex = exp(-dt)
                cjk[j] = -ex; ejk[j] = -cjk[j] * ejk[j]
                sjk[j] = -cjk[j] * sjk[j] + asf[k] * (1.0 - ex) + bsf[k] * ang[j] * (1.0 - (1.0 + dt) * ex)
            end
            for j in 2:nang; cjk[j] = -1.0; ejk[j] = -cjk[j] * ejk[j]; sjk[j] = -cjk[j] * sjk[j]; end
            kstale = b + 1                                   # Fortran DO index after `do 6 k = ngrs, ngre`
            for kp in b:-1:a, j in 2:nang
                k = FIX_EDDFAC_PLANAR[] ? kp : kstale
                dt = dtau[k] / ang[j]; ex = exp(-dt)
                cjk[j] = -ex; ejk[j] = -cjk[j] * ejk[j]
                sjk[j] = -cjk[j] * sjk[j] + asf[k] * (1.0 - ex) + bsf[k] * ang[j] * (dt - 1.0 + ex)
            end
            for j in 2:nang; xim[j] = sjk[j] / (1.0 + ejk[j]); end
            xim[1] = xim[2]
        end
        lribc == 1 && (xim[1:nang] .= gf(:xipl))
        if lribc == 3
            for j in 1:nang
                xim[j] = (cc * ern[a] + 1.5 * frn[a] * dtau[a]) / (4.0 * cpi) + 3.0 * ang[j] * frn[a] / (4.0 * cpi)
            end
        end
        for k in a:b
            for j in 2:nang
                dt = 0.5 * dtau[k] / ang[j]; ex = exp(-dt)
                xi0[j] = sf[k] * (1.0 - ex) + bsf[k] * ang[j] * (1.0 - (1.0 + dt) * ex) + xim[j] * ex
                dt = 2.0 * dt; ex = exp(-dt)
                xip[j] = asf[k] * (1.0 - ex) + bsf[k] * ang[j] * (1.0 - (1.0 + dt) * ex) + xim[j] * ex
            end
            xi0[1] = xi0[2]; xip[1] = xip[2]
            for j in 1:nang; xim[j] = xip[j]; end
            xmom0[k] = 0.0; xmom2[k] = 0.0
            _eddf!(nang, ang, xi0, xmom0, xmom2, k)
            k == b && s!(:geddr, _eddgr(nang, ang, xip))
        end
        lrobc == 1 && (xip[1:nang] .= gf(:ximr))
        for k in b:-1:a
            for j in 2:nang
                dt = 0.5 * dtau[k] / ang[j]; ex = exp(-dt)
                xi0[j] = asf[k] * (1.0 - ex) + bsf[k] * ang[j] * (dt - 1.0 + ex) + xip[j] * ex
                dt = 2.0 * dt; ex = exp(-dt)
                xim[j] = asf[k] * (1.0 - ex) + bsf[k] * ang[j] * (dt - 1.0 + ex) + xip[j] * ex
            end
            xi0[1] = xi0[2]; xim[1] = xim[2]
            for j in 1:nang; xip[j] = xim[j]; end
            _eddf!(nang, ang, xi0, xmom0, xmom2, k)
            fedd[k] = max(0.0, min(xmom2[k] / xmom0[k], 1.0))
            k == a && s!(:geddl, _eddg(nang, ang, xim))
            s!(:geddl, max(0.5, min(gf(:geddl), 1.0)))
        end
        return nothing
    end
    mu == 2 || error("eddfac!: mu must be 0 or 2")
    rp, sl, sr, p, xang = vf(:rp), vf(:sl), vf(:sr), vf(:p), vf(:xang)
    ncor = gi(:ncor)
    for k in b:-1:a; source!(k); end
    # Background split: the formal solution of the excess I − I_b over the isotropic background I_b = ximr: source S − I_b,
    # nothing incoming; the positivity clamps act on the total, I_x ≥ −I_b
    bg = lrobc == 1; Ib = bg ? gf(:ximr) : 0.0; lo = bg ? -Ib : 0.0
    bg && (@inbounds for k in a:b; sf[k] -= Ib; end)
    function sweep2!()
        length(BZC) < length(sl) && resize!(BZC, length(sl)); cl = BZC
        bezier_layers!(sl, sr, cl, sf, dtau, a, b)
        @inbounds for k in a:b
            l = 2 * (k - a) + 1
            rp[l] = rn[k]; rp[l+1] = 0.5 * (rn[k] + rn[k+1])
        end
        lmax = 2 * (b - a + 1) + 1
        rp[lmax] = rn[b+1]
        tie = TD.FLUXTIE[][2] > 0; HE = TD.HEDD
        tie && (length(HE) < length(fedd) && resize!(HE, length(fedd)); fill!(HE, 0.0))
        for j in 1:ncor; p[j] = Float64(j - 1) * rp[1] / Float64(ncor); end
        nray = (ncor + 1) + 2 * (b + 1 - a)
        for j in ncor+1:nray; p[j] = rp[j - ncor]; end
        lrobc == 1 && (xim[1:nray] .= bg ? 0.0 : gf(:ximr))
        FX = TD.FXEDD; bg && length(FX) < length(fedd) && resize!(FX, length(fedd))
        exb, alb, beb, gab, xangb = _sweep_bufs(nray, lmax)
        # inward sweep along tangent rays
        for l in lmax-1:-1:1
            k = a + (l - 1) ÷ 2; nj = ncor + l
            @inbounds for j in 1:nj
                xjl = _sqrtdom(rp[l]^2 - p[j]^2); xjlp1 = _sqrtdom(rp[l+1]^2 - p[j]^2)
                dtjl = dn[k] * chifn[k] * (xjlp1 - xjl); (ex, al, be, ga) = _bzcoef(dtjl)
                xip[j] = al * sl[l] + be * sr[l] + ga * cl[l] + ex * xim[j]
                TD.SWON[] && xip[j] < lo && (SWMARK[1, k] = true)
                xa = _sqrtdom(1.0 - p[j]^2 / rp[l]^2)
                xang[j] = xa
                exb[j, l] = ex; alb[j, l] = al; beb[j, l] = be; gab[j, l] = ga; xangb[j, l] = xa
            end
            for j in 1:nj; xim[j] = xip[j]; end
            if iseven(l)
                k = a + (l - 1) ÷ 2
                xmom0[k] = 0.0; xmom2[k] = 0.0
                _eddf!(nj, xang, xip, xmom0, xmom2, k)
                tie && (HE[k] = -_mom1(nj, xang, xip))          # inward-moving rays: −∫ I |μ| dμ
            end
            l == 1 && s!(:geddl, _eddg(nj, xang, xip))
        end
        if lribc == 1
            @inbounds for j in 1:ncor+1; xang[j] = xangb[j, 1]; xim[j] = gf(:xipl) - Ib; end
        end
        if lribc == 3                                    # (uses the planar quadrature ang(j), as in TITAN 1.2)
            @inbounds for j in 1:ncor+1
                xang[j] = xangb[j, 1]
                xim[j] = (cc * ern[a] + 1.5 * frn[a] * dtau[a]) / (4.0 * cpi) + 3.0 * ang[j] * frn[a] / (4.0 * cpi) - Ib
            end
        end
        # outward sweep (reuses ray optical-depth exponentials and angles from inward sweep)
        for l in 2:lmax
            m = l - 1; nj = ncor + m
            if l < lmax
                @inbounds for j in 1:nj
                    xip[j] = alb[j, m] * sr[m] + beb[j, m] * sl[m] + gab[j, m] * cl[m] + exb[j, m] * xim[j]
                    TD.SWON[] && xip[j] < lo && (SWMARK[2, a + (m - 1) ÷ 2] = true)
                    xang[j] = xangb[j, l]
                end
            else
                @inbounds for j in 1:nj
                    xip[j] = alb[j, m] * sr[m] + beb[j, m] * sl[m] + gab[j, m] * cl[m] + exb[j, m] * xim[j]
                    TD.SWON[] && xip[j] < lo && (SWMARK[2, a + (m - 1) ÷ 2] = true)
                    xang[j] = _sqrtdom(1.0 - p[j]^2 / rp[l]^2)
                end
            end
            for j in 1:nj; xim[j] = xip[j]; end
            if HPON[] && isodd(l)
                length(HPLUS) < length(fedd) && resize!(HPLUS, length(fedd))
                HPLUS[a + (l - 1) ÷ 2] = -0.5 * _mom1(nj, xang, xim)
            end
            if iseven(l)
                k = a + (l - 1) ÷ 2
                xang[nj+1] = 0.0
                _eddf!(nj + 1, xang, xim, xmom0, xmom2, k)
                if tie && bg && TD.TIEX[]      # h_x = H_x/J_x of the excess (xmom0 = −2J_x); no excess: no flux, whatever h_x
                    HX = TD.HXEDD; length(HX) < length(fedd) && resize!(HX, length(fedd))
                    hx = (HE[k] + _mom1(nj + 1, xang, xim)) / xmom0[k]; HX[k] = isfinite(hx) ? clamp(hx, -1.0, 1.0) : 0.0
                end
                tie && (h = (HE[k] + _mom1(nj + 1, xang, xim)) / (xmom0[k] - 2Ib); TD.SWON[] && _swh(k, h); HE[k] = isfinite(h) ? clamp(h, -1.0, 1.0) : 0.0)
                if bg      # excess moments; xmom0, xmom2 are −2J_x, −2K_x (μ decreases along the ray index), the background's −2I_b, −2I_b/3
                    FX[k] = abs(xmom0[k]) > 1e-10 * Ib && isfinite(xmom2[k] / xmom0[k]) ? max(0.0, min(xmom2[k] / xmom0[k], 1.0)) : 1.0 / 3.0
                    fedd[k] = max(0.0, min((xmom2[k] - 2Ib / 3) / (xmom0[k] - 2Ib), 1.0))
                    TD.SWON[] && _swf(k, xmom2[k] - 2Ib / 3, xmom0[k] - 2Ib)
                else
                fedd[k] = max(0.0, min(xmom2[k] / xmom0[k], 1.0))
                TD.SWON[] && _swf(k, xmom2[k], xmom0[k])
                end
            end
            if l == lmax
                EDDG_MU0[] && (xang[nj+1] = 0.0; xip[nj+1] = xip[nj])
                if bg      # outgoing excess only: g_x = H_x+/J_x+ (TD.GXEDD); TITAN's g of the total field for the rest of the code
                    n_ = EDDG_MU0[] ? nj + 1 : nj; s0 = 0.0
                    @inbounds for i in 1:n_-1; s0 += 0.5 * (xip[i] + xip[i+1]) * (xang[i+1] - xang[i]); end
                    s1 = _mom1(n_, xang, xip)
                    # (μ = xang decreases along the ray index, so ∫_0^1 I dμ = −s0 and ∫_0^1 I μ dμ = −s1; the background gives I_b, I_b/2)
                    TD.GXEDD[] = abs(s0) > 1e-10 * Ib && isfinite(s1 / s0) ? clamp(s1 / s0, 0.0, 1.0) : 0.5
                    TD.SWON[] && _swg(b, -s1 + 0.5 * Ib, -s0 + Ib)
                    s!(:geddr, _gout(-s1 + 0.5 * Ib, -s0 + Ib))
                else
                TD.SWON[] && (let (s1_, s0_) = _eddg_parts(EDDG_MU0[] ? nj + 1 : nj, xang, xip); _swg(b, s1_, s0_) end)
                s!(:geddr, _eddgr(EDDG_MU0[] ? nj + 1 : nj, xang, xip))
                end
            end
            s!(:geddr, max(0.5, min(gf(:geddr), 1.0)))
        end
        tie && tiew!(a, b, dtau)
    end
    TD.SWON[] && fill!(SWMARK, false)
    sweep2!()
    if TD.SWON[]
        @inbounds for k in a:b; TD.swg(SW_RNI, k, SWMARK[1, k]); TD.swg(SW_RNO, k, SWMARK[2, k]); end
    end
    if CSENS_REQ[]
        swon_ = TD.SWON[]; TD.SWON[] = false      # (the sensitivity sweeps are perturbed evaluations: not part of the census)
        try closure_sens!(sweep2!, a, b, sf, dtau, matsrc) finally TD.SWON[] = swon_ end
    end
    nothing
end
"SWDIAG scratch: per zone, a ray of the inward (row 1) / outward (row 2) sweep was clamped to −I_b (any layer of the zone)"
const SWMARK = TD.SWON[] ? zeros(Bool, 2, TF.MGR) : zeros(Bool, 0, 0)
const SWEEP_EX = Ref(zeros(0, 0))
const SWEEP_AL = Ref(zeros(0, 0))
const SWEEP_BE = Ref(zeros(0, 0))
const SWEEP_GA = Ref(zeros(0, 0))
const SWEEP_XANG = Ref(zeros(0, 0))
const BZC = Float64[]          # control points of the Bezier layers (eddfac!)
@inline function _sweep_bufs(nray::Int, lmax::Int)
    exb = SWEEP_EX[]
    if size(exb, 1) < nray || size(exb, 2) < lmax
        nr = max(nray, size(exb, 1)); lm = max(lmax, size(exb, 2))
        SWEEP_EX[] = zeros(nr, lm); SWEEP_AL[] = zeros(nr, lm); SWEEP_BE[] = zeros(nr, lm)
        SWEEP_GA[] = zeros(nr, lm); SWEEP_XANG[] = zeros(nr, lm)
    end
    (SWEEP_EX[], SWEEP_AL[], SWEEP_BE[], SWEEP_GA[], SWEEP_XANG[])
end

"FLUXTIE weights per interface from the flux-mean optical depth measured from the outer boundary (TD.FLUXTIE)."
function tiew!(a, b, dtau)
    τ1, τ2 = TD.FLUXTIE[]; W = TD.TIEW
    length(W) < length(dtau) && resize!(W, length(dtau)); fill!(W, 0.0)
    τ = 0.0
    @inbounds for k in b:-1:a+1
        τ += dtau[k]
        W[k] = τ <= τ1 ? 1.0 : τ >= τ2 ? 0.0 : (q = log(τ2 / τ) / log(τ2 / τ1); q * q * (3 - 2q))
    end
    nothing
end

"Exact Dual formal solution (spherical mu = 2) for 1-partial forward-mode J*v."
function eddfac_dual(c, P, a, b, chifn, xkpn, plfn, dn, tn, ern, frn, rn, xs1, xs2, ::Type{T}, dbuf, slqbuf, material, slimp::Bool, cplz; ximr = P.ximr) where {T}
    mgr = TF.MGR
    vbuf(nm, n) = get!(() -> zeros(T, n), dbuf, (:eddf_v, nm, T, n))::Vector{T}
    mbuf(nm, nr, lm) = get!(() -> zeros(T, nr, lm), dbuf, (:eddf_m, nm, T, nr, lm))::Matrix{T}
    fedd = vbuf(:fedd, mgr); HE = vbuf(:HE, mgr); HX = vbuf(:HX, mgr); FX = vbuf(:FX, mgr); TW = vbuf(:TW, mgr)
    @inbounds for k in 1:mgr
        fedd[k] = k <= length(c.fedd) ? T(c.fedd[k]) : zero(T)
        HE[k] = k <= length(TD.HEDD) ? T(TD.HEDD[k]) : zero(T)
        HX[k] = k <= length(TD.HXEDD) ? T(TD.HXEDD[k]) : zero(T)
        FX[k] = k <= length(TD.FXEDD) ? T(TD.FXEDD[k]) : zero(T)
        TW[k] = k <= length(TD.TIEW) ? T(TD.TIEW[k]) : zero(T)
    end
    if gi(:ltran) > 1
        @inbounds for k in a-1:b+2; fedd[k] = T(1.0 / 3.0); end
        return (fedd, HE, HX, FX, TW, T(0.5))
    end
    c.mu == 2 || error("eddfac_dual: only mu = 2 supported")
    sf = vbuf(:sf, mgr); dtau = vbuf(:dtau, mgr)
    xmom0 = vbuf(:xmom0, mgr); xmom2 = vbuf(:xmom2, mgr)
    lmax = 2 * (b - a + 1) + 1; ncor = gi(:ncor); nray = (ncor + 1) + 2 * (b + 1 - a)
    rp = vbuf(:rp, lmax); sl = vbuf(:sl, lmax); sr = vbuf(:sr, lmax); cl = vbuf(:cl, lmax)
    p = vbuf(:p, nray + 2); xim = vbuf(:xim, nray + 2); xip = vbuf(:xip, nray + 2); xang = vbuf(:xang, nray + 2)
    exb = mbuf(:ex, nray + 2, lmax); alb = mbuf(:al, nray + 2, lmax); beb = mbuf(:be, nray + 2, lmax); gab = mbuf(:ga, nray + 2, lmax); xangb = mbuf(:xang, nray + 2, lmax)
    # (docs §46.2) the opacities of the closure are the residual's own (chifn, xkpn at the iterate under its star light, Duals included), the ones the Float closure reads after the second
    # pass of fill_opac!; the local default-star-light opacities of sl_sweep! (slqbuf (:locop)) are the optical depth of the star-light sweep only
    chiL, kpL = chifn, xkpn
    neL = (material !== nothing && slimp) ? get(slqbuf, (:locop_ne, T), nothing) : nothing
    xnen = vf(:xnen); csige = P.csige; cc = P.cc; cpi = P.cpi
    lribc, lrobc = P.lribc, P.lrobc; matsrc = TD.EDD_MATERIAL_SOURCE[]; scat = EDD_SCATTER[]
    @inbounds for k in b:-1:a
        chi = chiL[k]; kp = kpL[k]; pl = plfn[k]; ρ = dn[k]; E = ern[k]
        ne = (neL !== nothing && k <= length(neL::Vector{T})) ? (neL::Vector{T})[k] :
             xnen[k] * (ρ / ForwardDiff.value(ρ)) * (cplz(k) && ForwardDiff.value(xs1[k]) > 0 ? xs1[k] / ForwardDiff.value(xs1[k]) : one(T))
        TD.SWON[] && TD.swg(SW_CSCAT, k, matsrc && scat && ForwardDiff.value(chi * ρ) > ForwardDiff.value(kp * ρ + csige * ne))
        sf[k] = matsrc ?
            (scat && chi * ρ > kp * ρ + csige * ne ?
             (kp * pl + (chi - kp) * E * cc / (4.0 * cpi)) / chi :
             (kp * ρ * pl + csige * ne * E * cc / (4.0 * cpi)) / (kp * ρ + csige * ne)) :
            ((chi * ρ - csige * ne) * pl + csige * ne * E * cc / (4.0 * cpi)) / (chi * ρ)
        dtau[k] = chi * ρ * (rn[k+1] - rn[k])
    end
    bg = lrobc == 1; Ib = bg ? ximr : 0.0; lo = bg ? -Ib : 0.0
    TD.SWON[] && fill!(SWMARK, false)
    bg && (@inbounds for k in a:b; sf[k] -= Ib; end)
    bezier_layers!(sl, sr, cl, sf, dtau, a, b)
    @inbounds for k in a:b
        l = 2 * (k - a) + 1
        rp[l] = rn[k]; rp[l+1] = 0.5 * (rn[k] + rn[k+1])
    end
    rp[lmax] = rn[b+1]
    tie = TD.FLUXTIE[][2] > 0
    tie && fill!(HE, zero(T))
    @inbounds for j in 1:ncor; p[j] = Float64(j - 1) * rp[1] / Float64(ncor); end
    @inbounds for j in ncor+1:nray; p[j] = rp[j - ncor]; end
    lrobc == 1 && (@inbounds for j in 1:nray; xim[j] = T(bg ? 0.0 : ximr); end)
    for l in lmax-1:-1:1
        k = a + (l - 1) ÷ 2; nj = ncor + l
        @inbounds for j in 1:nj
            xjlp1 = _sqrtdom(rp[l+1]^2 - p[j]^2)
            if j == nj
                xjl = zero(T); xa = zero(T)
            elseif l == 1
                q = Float64(j - 1) / Float64(ncor)
                xa = T(sqrt(1.0 - q^2)); xjl = rp[1] * xa
            else
                xjl = _sqrtdom(rp[l]^2 - p[j]^2); xa = _sqrtdom(1.0 - p[j]^2 / rp[l]^2)
            end
            dtjl = dn[k] * chiL[k] * (xjlp1 - xjl); (ex, al, be, ga) = _bzcoef(dtjl)
            xip[j] = al * sl[l] + be * sr[l] + ga * cl[l] + ex * xim[j]
            TD.SWON[] && ForwardDiff.value(xip[j]) < lo && (SWMARK[1, k] = true)
            xang[j] = xa
            exb[j, l] = ex; alb[j, l] = al; beb[j, l] = be; gab[j, l] = ga; xangb[j, l] = xa
        end
        @inbounds for j in 1:nj; xim[j] = xip[j]; end
        if iseven(l)
            k = a + (l - 1) ÷ 2
            xmom0[k] = zero(T); xmom2[k] = zero(T)
            _eddf!(nj, xang, xip, xmom0, xmom2, k)
            tie && (HE[k] = -_mom1(nj, xang, xip))
        end
    end
    if lribc == 1
        xipl = gf(:xipl)
        @inbounds for j in 1:ncor+1; xang[j] = xangb[j, 1]; xim[j] = T(xipl - Ib); end
    elseif lribc == 3
        ang = vf(:ang)
        @inbounds for j in 1:ncor+1
            xang[j] = xangb[j, 1]
            xim[j] = (cc * ern[a] + 1.5 * frn[a] * dtau[a]) / (4.0 * cpi) + 3.0 * ang[j] * frn[a] / (4.0 * cpi) - Ib
        end
    end
    geddr = T(P.geddr)
    for l in 2:lmax
        m = l - 1; nj = ncor + m
        if l < lmax
            @inbounds for j in 1:nj
                xip[j] = alb[j, m] * sr[m] + beb[j, m] * sl[m] + gab[j, m] * cl[m] + exb[j, m] * xim[j]
                TD.SWON[] && ForwardDiff.value(xip[j]) < lo && (SWMARK[2, a + (m - 1) ÷ 2] = true)
                xang[j] = xangb[j, l]
            end
        else
            @inbounds for j in 1:nj
                xip[j] = alb[j, m] * sr[m] + beb[j, m] * sl[m] + gab[j, m] * cl[m] + exb[j, m] * xim[j]
                TD.SWON[] && ForwardDiff.value(xip[j]) < lo && (SWMARK[2, a + (m - 1) ÷ 2] = true)
                xang[j] = _sqrtdom(1.0 - p[j]^2 / rp[l]^2)
            end
        end
        @inbounds for j in 1:nj; xim[j] = xip[j]; end
        if iseven(l)
            k = a + (l - 1) ÷ 2
            xang[nj+1] = zero(T)
            _eddf!(nj + 1, xang, xim, xmom0, xmom2, k)
            if tie && bg && TD.TIEX[]
                hx = _qd(HE[k] + _mom1(nj + 1, xang, xim), xmom0[k])
                HX[k] = isfinite(hx) ? clamp(hx, -1.0, 1.0) : zero(T)
            end
            tie && (h = _qd(HE[k] + _mom1(nj + 1, xang, xim), xmom0[k] - 2Ib); TD.SWON[] && _swh(k, h); HE[k] = isfinite(h) ? clamp(h, -1.0, 1.0) : zero(T))
            if bg
                FX[k] = abs(xmom0[k]) > 1e-10 * Ib && isfinite(xmom2[k] / xmom0[k]) ? max(0.0, min(_qd(xmom2[k], xmom0[k]), 1.0)) : T(1.0 / 3.0)
                fedd[k] = max(0.0, min(_qd(xmom2[k] - 2Ib / 3, xmom0[k] - 2Ib), 1.0))
                TD.SWON[] && _swf(k, xmom2[k] - 2Ib / 3, xmom0[k] - 2Ib)
            else
                fedd[k] = max(0.0, min(_qd(xmom2[k], xmom0[k]), 1.0))
                TD.SWON[] && _swf(k, xmom2[k], xmom0[k])
            end
        end
        if l == lmax
            EDDG_MU0[] && (xang[nj+1] = zero(T); xip[nj+1] = xip[nj])
            if bg
                n_ = EDDG_MU0[] ? nj + 1 : nj; s0 = zero(T)
                @inbounds for i in 1:n_-1; s0 += 0.5 * (xip[i] + xip[i+1]) * (xang[i+1] - xang[i]); end
                s1 = _mom1(n_, xang, xip)
                TD.SWON[] && _swg(b, -s1 + 0.5 * Ib, -s0 + Ib)
                geddr = _gout(-s1 + 0.5 * Ib, -s0 + Ib)
            else
                TD.SWON[] && (let (s1_, s0_) = _eddg_parts(EDDG_MU0[] ? nj + 1 : nj, xang, xip); _swg(b, s1_, s0_) end)
                geddr = _eddgr(EDDG_MU0[] ? nj + 1 : nj, xang, xip)
            end
            geddr = max(0.5, min(geddr, 1.0))
        end
    end
    if tie
        τ1, τ2 = TD.FLUXTIE[]; fill!(TW, zero(T)); τ = zero(T)
        @inbounds for k in b:-1:a+1
            τ += dtau[k]
            TW[k] = τ <= τ1 ? one(T) : τ >= τ2 ? zero(T) : (q = log(τ2 / τ) / log(τ2 / τ1); q * q * (3 - 2q))
        end
    end
    if TD.SWON[]
        @inbounds for k in a:b; TD.swg(SW_RNI, k, SWMARK[1, k]); TD.swg(SW_RNO, k, SWMARK[2, k]); end
    end
    (fedd, HE, HX, FX, TW, geddr)
end

const CSENS_REQ = Ref(false); const CSENS_SKIP = Ref(false)
TD.CSENS_HOOK[] = () -> (CSENS_SKIP[] && return nothing; CSENS_REQ[] = true; try eddfac!() finally CSENS_REQ[] = false end)
"""
CLOSJ: sensitivities of the formal-solution outputs (f, h, h_x, f_x, tie weight, g) with respect to the source function S_i and the optical depth increment
dtau_i of the zones i = m-1..m+1 (central differences of the sweep, relative step 1e-3). See TitanDriver.CSENS.
"""
function closure_sens!(sweep!, a, b, sf, dtau, matsrc)
    cs = TD.CSENS; mgr = TF.MGR; tie = TD.FLUXTIE[][2] > 0
    arrs = Pair{Symbol,Any}[:f => vf(:fedd)]
    tie && length(TD.HEDD) >= b + 1 && push!(arrs, :h => TD.HEDD, :w => TD.TIEW)
    tie && length(TD.HXEDD) >= b + 1 && push!(arrs, :hx => TD.HXEDD)
    length(TD.FXEDD) >= b && push!(arrs, :fx => TD.FXEDD)
    snap() = (Dict(n => copy(a_) for (n, a_) in arrs), gf(:geddr))
    for (n, _) in arrs
        haskey(cs.S, n) && size(cs.S[n], 1) == mgr || (cs.S[n] = zeros(mgr, 3); cs.T[n] = zeros(mgr, 3))
        fill!(cs.S[n], 0.0); fill!(cs.T[n], 0.0)
    end
    fill!(cs.gS, 0.0); fill!(cs.gT, 0.0)
    g0 = gf(:geddr); gl0 = gf(:geddl); (base, base_g) = snap()
    chif = vf(:chifn)
    nt = Threads.nthreads()
    if nt > 1 && gi(:mu) == 2 && (b - a + 1) >= 2nt
        closure_sens_mt!(a, b, sf, dtau, chif, base, base_g, arrs, cs, nt)
    else
        for i in a:b, typ in (:S, :T)
            # (the ray optical depths of the sweep are built from dn*chifn, not from the dtau array: perturb both consistently)
            x0 = typ === :S ? sf[i] : dtau[i]; c0 = chif[i]; d0 = dtau[i]; δ = 1e-4 * abs(x0) + 1e-300
            function setx!(sgn)
                if typ === :S; sf[i] = x0 + sgn * δ; else; dtau[i] = d0 * (1 + sgn * 1e-4); chif[i] = c0 * (1 + sgn * 1e-4); end
            end
            setx!(+1); sweep!(); (sp, gp) = snap()
            sf[i] = typ === :S ? x0 : sf[i]; dtau[i] = d0; chif[i] = c0
            for (n, _) in arrs
                M = typ === :S ? cs.S[n] : cs.T[n]
                for m in max(a, i - 1):min(b, i + 1); M[m, i - m + 2] = (sp[n][m] - base[n][m]) / δ; end
            end
            i >= b - 1 && ((typ === :S ? cs.gS : cs.gT)[i - (b - 1) + 1] = (gp - base_g) / δ)
        end
        sweep!()
    end
    s!(:geddr, g0); s!(:geddl, gl0)          # (outputs back at the base state)
    cs.a = a; cs.b = b; cs.msrc = matsrc; cs.scat = EDD_SCATTER[]; cs.valid = true
    nothing
end

function closure_sens_mt!(a, b, sf0, dtau0, chif0, base, base_g, arrs, cs, nt)
    rn, dn, ern, frn, ang = vf(:rn), vf(:dn), vf(:ern), vf(:frn), vf(:ang)
    ncor = gi(:ncor); lribc, lrobc = gi(:lribc), gi(:lrobc)
    cc, cpi = gf(:cc), gf(:cpi); xipl, ximr = gf(:xipl), gf(:ximr)
    bg = lrobc == 1; Ib = bg ? ximr : 0.0
    tie = TD.FLUXTIE[][2] > 0; tiex = tie && bg && TD.TIEX[]; mu0 = EDDG_MU0[]
    lmax = 2 * (b - a + 1) + 1; nray = (ncor + 1) + 2 * (b + 1 - a); mgr = length(sf0)
    rp = zeros(lmax); p = zeros(nray)
    @inbounds for k in a:b; l = 2 * (k - a) + 1; rp[l] = rn[k]; rp[l+1] = 0.5 * (rn[k] + rn[k+1]); end
    rp[lmax] = rn[b+1]
    @inbounds for j in 1:ncor; p[j] = Float64(j - 1) * rp[1] / Float64(ncor); end
    @inbounds for j in ncor+1:nray; p[j] = rp[j - ncor]; end
    next = Threads.Atomic{Int}(a)
    @sync for _ in 1:nt
        Threads.@spawn begin
            sf = copy(sf0); dtau = copy(dtau0); chif = copy(chif0)
            sl = zeros(lmax); sr = zeros(lmax); cl = zeros(lmax)
            xim = zeros(nray + 2); xip = zeros(nray + 2); xang = zeros(nray + 2)
            xmom0 = zeros(mgr); xmom2 = zeros(mgr)
            fedd = zeros(mgr); HE = zeros(mgr); HX = zeros(mgr); FX = zeros(mgr); TW = zeros(mgr)
            sp = Dict{Symbol,Vector{Float64}}(:f => fedd, :h => HE, :w => TW, :hx => HX, :fx => FX)
            while true
                i = Threads.atomic_add!(next, 1)
                i > b && break
                for typ in (:S, :T)
                    x0 = typ === :S ? sf0[i] : dtau0[i]; c0 = chif0[i]; d0 = dtau0[i]; δ = 1e-4 * abs(x0) + 1e-300
                    if typ === :S; sf[i] = x0 + δ; else; dtau[i] = d0 * (1 + 1e-4); chif[i] = c0 * (1 + 1e-4); end
                    bezier_layers!(sl, sr, cl, sf, dtau, a, b)      # (TD.SWON is off here: eddfac! switches the census off around the sensitivity sweeps)
                    tie && fill!(HE, 0.0)
                    lrobc == 1 && (xim[1:nray] .= bg ? 0.0 : ximr)
                    for l in lmax-1:-1:1
                        k = a + (l - 1) ÷ 2; nj = ncor + l
                        @inbounds for j in 1:nj
                            xjl = _sqrtdom(rp[l]^2 - p[j]^2); xjlp1 = _sqrtdom(rp[l+1]^2 - p[j]^2)
                            dtjl = dn[k] * chif[k] * (xjlp1 - xjl); (ex, al, be, ga) = _bzcoef(dtjl)
                            xip[j] = al * sl[l] + be * sr[l] + ga * cl[l] + ex * xim[j]
                            xang[j] = _sqrtdom(1.0 - p[j]^2 / rp[l]^2)
                        end
                        @inbounds for j in 1:nj; xim[j] = xip[j]; end
                        if iseven(l)
                            k = a + (l - 1) ÷ 2; xmom0[k] = 0.0; xmom2[k] = 0.0
                            _eddf!(nj, xang, xip, xmom0, xmom2, k)
                            tie && (HE[k] = -_mom1(nj, xang, xip))
                        end
                    end
                    if lribc == 1
                        @inbounds for j in 1:ncor+1; xang[j] = sqrt(1.0 - p[j]^2 / rp[1]^2); xim[j] = xipl - Ib; end
                    elseif lribc == 3
                        @inbounds for j in 1:ncor+1
                            xang[j] = sqrt(1.0 - p[j]^2 / rp[1]^2)
                            xim[j] = (cc * ern[a] + 1.5 * frn[a] * dtau[a]) / (4.0 * cpi) + 3.0 * ang[j] * frn[a] / (4.0 * cpi) - Ib
                        end
                    end
                    gp = base_g
                    for l in 2:lmax
                        k = a + (l - 2) ÷ 2; nj = ncor + l - 1
                        @inbounds for j in 1:nj
                            xjl = _sqrtdom(rp[l]^2 - p[j]^2); xjlm1 = _sqrtdom(rp[l-1]^2 - p[j]^2)
                            dtjl = dn[k] * chif[k] * (xjl - xjlm1); (ex, al, be, ga) = _bzcoef(dtjl)
                            xip[j] = al * sr[l-1] + be * sl[l-1] + ga * cl[l-1] + ex * xim[j]
                            xang[j] = _sqrtdom(1.0 - p[j]^2 / rp[l]^2)
                        end
                        @inbounds for j in 1:nj; xim[j] = xip[j]; end
                        if iseven(l)
                            k = a + (l - 1) ÷ 2; xang[nj+1] = 0.0
                            _eddf!(nj + 1, xang, xim, xmom0, xmom2, k)
                            if tiex
                                hx = (HE[k] + _mom1(nj + 1, xang, xim)) / xmom0[k]; HX[k] = isfinite(hx) ? clamp(hx, -1.0, 1.0) : 0.0
                            end
                            tie && (h = (HE[k] + _mom1(nj + 1, xang, xim)) / (xmom0[k] - 2Ib); HE[k] = isfinite(h) ? clamp(h, -1.0, 1.0) : 0.0)
                            if bg
                                FX[k] = abs(xmom0[k]) > 1e-10 * Ib && isfinite(xmom2[k] / xmom0[k]) ? max(0.0, min(xmom2[k] / xmom0[k], 1.0)) : 1.0 / 3.0
                                fedd[k] = max(0.0, min((xmom2[k] - 2Ib / 3) / (xmom0[k] - 2Ib), 1.0))
                            else
                                fedd[k] = max(0.0, min(xmom2[k] / xmom0[k], 1.0))
                            end
                        end
                        if l == lmax
                            mu0 && (xang[nj+1] = 0.0; xip[nj+1] = xip[nj])
                            if bg
                                n_ = mu0 ? nj + 1 : nj; s0 = 0.0
                                @inbounds for j in 1:n_-1; s0 += 0.5 * (xip[j] + xip[j+1]) * (xang[j+1] - xang[j]); end
                                s1 = _mom1(n_, xang, xip)
                                gp = _gout(-s1 + 0.5 * Ib, -s0 + Ib)
                            else
                                gp = _eddgr(mu0 ? nj + 1 : nj, xang, xip)
                            end
                            gp = max(0.5, min(gp, 1.0))
                        end
                    end
                    if tie
                        τ1, τ2 = TD.FLUXTIE[]; fill!(TW, 0.0); τ = 0.0
                        @inbounds for k in b:-1:a+1
                            τ += dtau[k]
                            TW[k] = τ <= τ1 ? 1.0 : τ >= τ2 ? 0.0 : (q = log(τ2 / τ) / log(τ2 / τ1); q * q * (3 - 2q))
                        end
                    end
                    sf[i] = sf0[i]; dtau[i] = dtau0[i]; chif[i] = chif0[i]
                    for (n, _) in arrs
                        M = typ === :S ? cs.S[n] : cs.T[n]
                        @inbounds for m in max(a, i - 1):min(b, i + 1); M[m, i - m + 2] = (sp[n][m] - base[n][m]) / δ; end
                    end
                    i >= b - 1 && ((typ === :S ? cs.gS : cs.gT)[i - (b - 1) + 1] = (gp - base_g) / δ)
                end
            end
        end
    end
    nothing
end

# ------------------------------------------------------------------ totnrg (totnrg.f)
"Energy bookkeeping. If `io` is given, appends the .nrg record (same columns as TITAN)."
function totnrg!(io = nothing)
    a, b = gi(:ngrs), gi(:ngre)
    mu, mup1, mum1 = gi(:mu), gi(:mup1), gi(:mum1); xmu, xmup1 = gf(:xmu), gf(:xmup1)
    xmtot, g, cgrav, cpi, dt = gf(:xmtot), gf(:g), gf(:cgrav), gf(:cpi), gf(:dtime)
    rn, ro, xmen, xmeo, un, uo, frn, fro = (vf(s) for s in (:rn, :ro, :xmen, :xmeo, :un, :uo, :frn, :fro))
    r, xm, u, fr, fc, ft, rmu, rmup1, rmum1 = (vf(s) for s in (:r, :xm, :u, :fr, :fc, :ft, :rmu, :rmup1, :rmum1))
    @inbounds for k in a:b+1
        r[k] = (rn[k] + ro[k]) / 2.0; xm[k] = xmtot - (xmen[k] + xmeo[k]) / 2.0
        u[k] = (un[k] + uo[k]) / 2.0; fr[k] = (frn[k] + fro[k]) / 2.0; fc[k] = 0.0; ft[k] = 0.0
        rmu[k] = r[k]^mu; rmup1[k] = r[k]^mup1; rmum1[k] = r[k]^mum1
    end
    d, eg, pg, er, et, egrt, dvol = (vf(s) for s in (:d, :eg, :pg, :er, :et, :egrt, :dvol))
    for (c, n, o) in ((d, :dn, :do), (eg, :egn, :ego), (pg, :pgn, :pgo), (er, :ern, :ero), (et, :etn, :eto), (egrt, :egrtn, :egrto))
        nn, oo = vf(n), vf(o)
        @inbounds for k in a:b; c[k] = 0.5 * (nn[k] + oo[k]); end
    end
    @inbounds for k in a:b; dvol[k] = (rmup1[k+1] - rmup1[k]) / xmup1; end
    dn, dvoln, egrtn, xmn, tescr, tescr0 = (vf(s) for s in (:dn, :dvoln, :egrtn, :xmn, :tescr, :tescr0))
    tee = 0.0
    @inbounds for k in a:b
        tescr[k] = dn[k] * dvoln[k] * (egrtn[k] + 0.25 * (un[k]^2 + un[k+1]^2) +
                   (0.5 - 0.25xmu) * g * (rn[k] + rn[k+1]) -
                   xmu * cpi * cgrav * (mor(xmn[k], rn[k]) + mor(xmn[k+1], rn[k+1]))) - tescr0[k]
        tee += tescr[k]                                     # (TITAN: BLAS ssum, same order)
    end
    s!(:tee, tee)
    u0, r0, xm0, fedd, qf, qv = vf(:u0), vf(:r0), vf(:xm0), vf(:fedd), vf(:qf), vf(:qv)
    urel_ne = u[b+1] - (rn[b+1] - ro[b+1]) / dt
    xmdot = gf(:phir0)
    gi(:leobc) == 3 && (xmdot = d[b] * urel_ne)
    phil0 = gf(:phil0)
    bracket(k, kc) = egrt[kc] + 0.5 * (u[k]^2 - u0[k]^2) + g * (0.5 - 0.25xmu) * (r[k] - r0[k]) -
                     cgrav * cpi * 2.0 * xmu * (mor(xm[k], r[k]) - mor(xm0[k], r0[k]))
    tes = gf(:teso) + dt * rmu[b+1] * xmdot * bracket(b + 1, b)
    tes = tes - dt * rmu[a] * phil0 * bracket(a, a)
    tew = gf(:tewo) + dt * (rmu[b+1] * u[b+1] * (pg[b] + fedd[b] * er[b] + (2.0 / 3.0) * d[b] * et[b]) -
                            rmu[a] * u[a] * (pg[a] + fedd[a] * er[a] + (2.0 / 3.0) * d[a] * et[a]))
    tel = gf(:telo) + dt * (rmu[b+1] * (fr[b+1] + fc[b+1] + ft[b+1]) - rmu[a] * (fr[a] + fc[a] + ft[a]))
    teq = gf(:teqo) + dt * (rmu[b+1] * u[b+1] * (qf[b+1] + qv[b+1]) - rmu[a] * u[a] * (qf[a] + qv[a]))
    tetot = tee + tes + tew + tel - teq
    s!(:tes, tes); s!(:tew, tew); s!(:tel, tel); s!(:teq, teq); s!(:tetot, tetot)
    if io !== nothing
        println(io, rpad(gi(:jstep), 5), join((fmt(x, 12, 4) for x in (gf(:timen), dt)), ""),
                fmt(tetot, 16, 8), join((fmt(x, 12, 4) for x in (tee, tes, tew, tel, teq)), ""))
    end
    nothing
end
"m/r, 0 at the regular centre (r = 0, m = 0)."
mor(m, r) = r == 0.0 ? 0.0 : m / r
fmt(x, w, d) = lpad(replace(string(round(x; sigdigits = d + 1)), "e" => "E"), w)

end # module
