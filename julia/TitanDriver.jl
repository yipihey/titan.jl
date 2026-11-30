"""
    TitanDriver

Phase-2 scaffold: TITAN's time-step control flow (step.f + the titan.f loop body)
re-implemented in Julia.  Every physics/numerics routine is still the Fortran
one, called through ccall, with all state in the mapped COMMON blocks.  Routines
can be swapped at two levels:

* top level (`ROUTINES[:matgen] = f` …): anything called directly by step;
* deep level (`install_hooks!`): `eos`/`opac`, which Fortran routines call
  internally, via the C shim in lib/src/hooks.c (eos_ -> Julia or eos_f_).
"""
module TitanDriver

include(joinpath(@__DIR__, "TitanFortran.jl"))
using .TitanFortran
const TF = TitanFortran
export TF

# ------------------------------------------------------------------ ccalls
const PTR = Dict{Symbol,Ptr{Cvoid}}()
fptr(s::Symbol) = get!(() -> TF.Libdl.dlsym(TF.load(), s), PTR, s)
fcall(s::Symbol) = ccall(fptr(s), Cvoid, ())
fmsg(code, xs = 0.0) = ccall(fptr(:port_msg_), Cvoid, (Ref{Int32}, Ref{Float64}), Int32(code), xs)
"Where Julia-backend messages go (TITAN writes them to the terminal and the .out file)."
const MSGIO = Ref{IO}(stdout)
"""
XMINT[] (Lagrangian grid, lgrid = 3): interior mass per steradian of each interface, fixed in time. The exterior mass is then not an unknown:
x_me = x_mtot − XMINT exactly (`TitanCore.xme_fixed!`), the shell masses never change (u_rel = 0), dm/dt ≡ 0. Empty (default) = TITAN's exterior mass unknown.
"""
const XMINT = Ref(Float64[])
"step.f messages; Fortran port_msg on the COMMON backend, Julia text (and errors instead of STOP) on the Julia backend."
# counts of Newton divergences (msg 1) and repeated steps (msg 5) on the Julia backend, for cost accounting (RUNREC)
const NDIV = Ref(0); const NREP = Ref(0)
function msg(code, xs = 0.0)
    TF.BACKEND[] === :common && return fmsg(code, xs)
    io = MSGIO[]
    code == 1 && (NDIV[] += 1); code == 5 && (NREP[] += 1)
    code == 1 && println(io, "  divergence. jtry = ", g(:jtry))
    code == 1 && io !== devnull && (n = Int(g(:neqn)); println(io, "    last Newton corrections per equation (zone, value): ",
                                   join(("($(TF.var(:kx)[i]), $(round(TF.var(:dx)[i], sigdigits = 3)))" for i in 1:n), " ")))
    code == 2 && error("TITAN step01: failure to converge after $(g(:ntry)) attempts (jstep $(g(:jstep)), t = $(g(:timen)))")
    code == 3 && println(io, "  changes over timestep ", xs, " times larger than limit")
    code == 4 && error("TITAN step02: total changes still too large after $(g(:nback)) attempts")
    code == 5 && println(io, "  repeat integration step with dtime = ", g(:dtime))
    nothing
end
"EOS / opacity entry points used by the Julia routines (Fortran through the hook shim by default)."
const EOS = Ref{Function}(() -> fcall(:eos_))
const OPAC = Ref{Function}(() -> fcall(:opac_))

"Routines called by step; replace an entry to swap in a Julia version."
const ROUTINES = Dict{Symbol,Function}(
    s => (() -> fcall(Symbol(s, "_"))) for s in
    (:peq, :matgen, :matslv, :maxdel, :update, :timstp, :reset, :totnrg))
ROUTINES[:posviol] = () -> (:none, 0)    # (TitanCore.posviol: acceptance test of a converged state, installed with the Julia routines)
ROUTINES[:refresh] = () -> nothing      # (TitanCore.refresh!, installed with the Julia routines; Fortran: the stale derived arrays of reset.f)
r(s) = ROUTINES[s]()
"""
`KRYLOV[]` (NKRYLOV, NewtonKrylov.jl, docs/POPIII_NEWTON_KRYLOV.md; default `nothing` = plain Newton): a function called right after matslv in `newton_linear!` that replaces the
band-Jacobian correction in `rhs` by the GMRES solution of the true Newton system, preconditioned by the band Jacobian. `nothing`: the two routine calls only (bit-identical).
"""
const KRYLOV = Ref{Any}(nothing)
"`DIAGHOOK[]` (diagnostic, default `nothing`; MGC13DIR in NewtonKrylov.jl): called at the start of `JuliaSolver.matslv!`, after the band matrices are assembled. Inert."
const DIAGHOOK = Ref{Any}(nothing)
"The linear part of a Newton iteration: assemble the band Jacobian and residual, solve for the correction in `rhs` (and, with NKRYLOV, refine it on the true Jacobian)."
newton_linear!() = (r(:matgen); r(:matslv); KRYLOV[] === nothing || KRYLOV[](); nothing)

# scalar accessors (zero-copy 0-dim views, cached)
const SV = Dict{Symbol,Array}()
sv(s::Symbol) = get!(() -> TF.var(s), SV, s)
g(s) = sv(s)[]
s!(s, x) = (a = sv(s); a[] = convert(eltype(a), x))

"""
Bookkeeping fixes (Phase 4), ON by default in the port:

* `FIX_CLOCK[]`: after a Newton-divergence retry (and in the rarely used
  "changes too large" branch) step.f calls reset, which sets timen = timeo, so the
  retried step is integrated with dtime but the clock does not advance.  Fixed by
  setting timen = timeo + dtime after reset.
* `FIX_ENERGY[]`: step.f calls timstp BEFORE totnrg, so the energy bookkeeping
  (boundary work, luminosity, surface and dissipation terms) is multiplied by the
  dt planned for the NEXT step (20x too large before a divergence retry).  Fixed
  by calling totnrg before timstp, i.e. with the dt actually taken.

`bitwise!(true)` (or env TITAN_BITWISE=1) switches both off for a bitwise
reproduction of TITAN 1.2.  Neither fix changes the solution of any step; they
change the time labels (hence tmax termination) and the energy diagnostic.
"""
const FIX_CLOCK = Ref(true)
const FIX_ENERGY = Ref(true)
"""
`EDD_MATERIAL_SOURCE[]`: source function of the Eddington-factor formal solution (eddfac).
false (TITAN): thermal absorption = χ_F ρ − σ_T n_e, i.e. the flux mean minus electron scattering. Exact for
TITAN's grey built-in opacities. For a tabulated material (χ_F a Rosseland mean, κ_P a Planck mean) that
difference is round-off/table noise wherever scattering dominates, and in hot thin gas it multiplies a Planck
function 1e9 times J, so the formal solution returns garbage (f clamped to 0 or 1).
true (set by `TitanMaterials.use!` for non-built-in materials): S = (κ_P ρ B + σ_T n_e J)/(κ_P ρ + σ_T n_e).
"""
const EDD_MATERIAL_SOURCE = Ref(false)
"""
`FLUXTIE[] = (τ1, τ2)` (S6, ENV FLUXTIE="τ1,τ2", default (0, 0) = off, TITAN): in optically thin zones the radiation momentum
row becomes the flux-factor closure F = h c E, h = H/J from the same formal solution that gives f = K/J (TitanCore.eddfac!,
spherical rays only), upwinded: r_k²F_k/c = r_c²(k−1) max(h, 0)_(k−1) E_(k−1) + r_c²(k) min(h, 0)_k E_k with zone-centre radii r_c
(a centred average leaves an undamped odd–even E mode). With f → 1 the two moment
equations decouple and r²E is pinned only by the outer boundary: F/cE reached 1.2 in quiet phases and 6–25 (E_r → 1e-7 at
step 87450) after the 107.5 M_sun shell fell back, with a near-null Newton direction (residual 2e-7, E_r correction ×1.5 per
iteration). The row is (1 − w) × moment equation + w × tie, w = 1 where the flux-mean optical depth from the outer boundary
τ ≤ τ1, 0 where τ ≥ τ2, smooth in log τ between. h and w are frozen with f for the step. The gas still feels χρF/c.
"""
const FLUXTIE = Ref((0.0, 0.0))
# Consistent variable-Eddington-factor (VEF) closure of the grey (and group) moments: the only path (the lagged closure and its
# switch VEFIMP were deleted, docs/POPIII_MULTIGROUP.md §45.1). Always on:
#  * The Eddington factors f = K/J and the outer boundary factor g = H/J (and h, if FLUXTIE is set) come from the formal solution of
#    the **Newton iterate** (TitanCore.eddfac! in every update!), so at convergence of every stage the moment equations are closed with
#    the factors of their own solution: no lag over the step, nor between the TR and BDF stages. This is the variable-Eddington-factor
#    iteration of Auer & Mihalas (1970, MNRAS 149, 65; 1970MNRAS.149...65A), which TITAN uses with f lagged (Gehmeyr & Mihalas 1994,
#    Physica D 77, 320; 1994PhyD...77..320G), done inside Newton: f is frozen in the band Jacobian of an iteration and refreshed at the
#    next iterate; the exact J v (AD_JV) carries ∂f/∂x.
#  * The static part of the radiation momentum equation, ∂(fE)/∂r + (3f − 1)E/r, is differenced in Auer's (1971, JQSRT 11, 573;
#    1971JQSRT..11..573A) sphericality-factor form: with ∂ ln(r² q)/∂r = (3f − 1)/(f r), ∂(fE)/∂r + (3f − 1)E/r = (r² q)⁻¹ ∂(r² q f E)/∂r
#    (as quoted in Higgins & Meiksin 2012, MNRAS 426, 2380, eqs. 26–29; for μ = 0 the factor is 1): across interface k between the zone
#    centres r_c,k−1 and r_c,k (r_c = (r_k + r_k+1)/2, where the formal solution samples f),
#        r_k² [ e^{s/2} f_k E_k − e^{−s/2} f_k−1 E_k−1 ],  s = (μ/4) (3 − 1/f_k−1 + 3 − 1/f_k) ln(r_c,k / r_c,k−1).
#    Auer's form is exact for χ = 0 for any f profile (f = 1: r_c² E constant); the trapezoid form of the geometric term leaves an error
#    per zone on the coarse log mesh (Δ ln r ≈ 0.25) that the transparent envelope accumulates to factors of 3 (F/cE = 3). The outer
#    boundary row is TITAN's F = c g E_s − π(2g + 1) I_in (g = H⁺/J⁺ of the outgoing rays, I_in = the isotropic CMB, ximr), which takes the
#    energy density at the boundary radius, E_s, from the zone-centre value by the same sphericality factor over the half zone.
#  * The incoming isotropic background I_b (the CMB, ximr) enters the formal solution only analytically (lrobc = 1). The transfer
#    equation is linear in I for a given source, and I_b is its solution for S = I_b, so the rays carry the excess I_x = I − I_b (source
#    S − I_b, nothing incoming, no positivity clamps; TitanCore.eddfac!) and the moments are completed with the background's exact
#    ones: f = (K_x + I_b/3)/(J_x + I_b), g = (H_x⁺ + I_b/4)/(J_x⁺ + I_b/2) (f_x = K_x/J_x in `FXEDD`, g_x in `GXEDD`). Integrating the
#    CMB numerically along the rays puts the quadrature error of f and g (~1e-3) on the full E_b, which at the edge (E_r ≈ E_b) is larger
#    than the starlight itself (×8 in the luminosity at the edge, t_g4_prod1). The rows keep the total field.
const FXEDD = Float64[]
const GXEDD = Ref(0.5)
"""
CLOSJ (ENV, default off): closure Jacobian. The Eddington factors f (fedd), the tie's h (HEDD, HXEDD, FXEDD), the tie weight (TIEW) and the outer-boundary
factor g (geddr) are functionals of the formal solution, which depends on the iterate only through the per-zone source function S_i and
optical-depth increment dtau_i. `TitanCore.closure_sens!` (at every matgen) finite-differences the formal-solution sweep with respect to S_i, dtau_i
and stores d(output_m)/d(S_i, dtau_i) for the band window i = m-1..m+1 (g: the last two zones); `TitanResidFast.closure_lift` rebuilds the closure arrays
as Duals, value + sum of sensitivity x (the Dual part of S_i, dtau_i computed from the iterate in the residual), so that the band Jacobian carries
the closure's dependence inside the window (the rest is left to the Krylov J v).
"""
mutable struct CSens
    valid::Bool; msrc::Bool; scat::Bool; a::Int; b::Int
    S::Dict{Symbol,Matrix{Float64}}; T::Dict{Symbol,Matrix{Float64}}
    gS::Vector{Float64}; gT::Vector{Float64}
end
const CSENS = CSens(false, false, false, 0, 0, Dict{Symbol,Matrix{Float64}}(), Dict{Symbol,Matrix{Float64}}(), zeros(2), zeros(2))
const CSENS_HOOK = Ref{Any}(nothing)
const CLOSJ = Ref(get(ENV, "CLOSJ", "0") == "1")
const HEDD = Float64[]          # h = H/J at zone centres (eddfac!, spherical)
"""
`TIEX[]` (provisional, ENV TIEX=1, default off; needs FLUXTIE; grey rows): FLUXTIE closes the flux with the EXCESS over the
isotropic background, F = h_x c (E − E_b), h_x = H_x/J_x of the rays' excess intensity (`HXEDD`; SLABTIE's slab term with f_x = K_x/J_x),
E_b = 4π I_b/c, instead of F = h c E with h = H_x/(J_x + I_b) (docs/POPIII_ENERGY.md §15). h carries the AMPLITUDE of the formal
solution's excess, i.e. its luminosity L_fs, which is not the conserved one: where E ≈ E_b the closure then sets r² F = L_fs E/E_fs whatever
arrives from inside, the difference is taken from the bath's energy in the zones where the two fields are comparable (E/E_b − 1 = −0.49),
and E relaxes only with the speed h c ≪ c. h_x is a ratio of moments of the excess alone (1 for a point source) and the bath, which
carries no flux, is not transported: E − E_b moves with h_x c. Identical to FLUXTIE for I_b = 0.
"""
const TIEX = Ref(false)
const HXEDD = Float64[]         # h_x = H_x/J_x at zone centres (eddfac!)
const TIEW = Float64[]          # weight of the tie at interface k
bitwise!(on::Bool = true) = (FIX_CLOCK[] = !on; FIX_ENERGY[] = !on; nothing)
get(ENV, "TITAN_BITWISE", "0") == "1" && bitwise!(true)

"""
`STAGE_HOOK[]` (S5): `f(kind::Symbol, dt)` called by the step functions right after every converged implicit solve, while
the new arrays hold the stage state and the old arrays its starting state: `:single` (TITAN's θ-scheme step, dt = dtime),
and from `Trbdf2` `:tr` (stage 1), `:bdf` (stage 2) and `:be` (backward-Euler fallback). Used by StarMaterial to book the
energy injected by the nuclear source and the energy lost through the boundary with the weights of the scheme.
"""
const STAGE_HOOK = Ref{Any}(nothing)
"""
SWDIAG=1 (diagnostic, default off; read-only: nothing is printed and no number changes when it is off or on): census of the non-smooth switches (branches on the
state) of the residual path. `swreg(name)` registers a switch and returns its id; `sw(id, k, cond)` returns `cond` unchanged and, with SWDIAG, stores the side taken
(1 = cond true, 2 = false) at zone index k; `swsnap!(tag, ks)` (called by Trbdf2.step_err! after every converged stage, :tr and :bdf) prints one line `SWD jstep J stage S
dt DT name=sides ...` with the sides of zones ks of every switch that was evaluated since the last snapshot ('.' = not evaluated there), then clears the store.
`SWGRP[]` is the group number (0 = grey) of the closure being evaluated; the closure switches are registered once per group.
"""
const SWON = Ref(get(ENV, "SWDIAG", "0") == "1")
const SWNAMES = String[]; const SWMAX = 1000
const SWCUR = SWON[] ? zeros(Int8, SWMAX, TF.MGR) : zeros(Int8, 0, 0)
"SWDIAG: cumulative number of evaluations (every attempt, every Newton iterate, J·v sweeps) at which the condition of switch id was TRUE at zone k, printed by `swever_report` at exit"
const SWEVER = SWON[] ? zeros(Int32, SWMAX, TF.MGR) : zeros(Int32, 0, 0)
const SWGRP = Ref(0)
function swreg(name::AbstractString)
    push!(SWNAMES, String(name)); length(SWNAMES) <= SWMAX || error("swreg: too many switches")
    length(SWNAMES)
end
"ids of a switch registered for the grey solution and each of 6 groups (index group + 1)"
swreg_grp(name::AbstractString) = [swreg(string(name, "@g", g)) for g in 0:6]
@inline function sw(id::Int, k::Int, c::Bool)
    SWON[] && (@inbounds SWCUR[id, k] = c ? Int8(1) : Int8(2); c && (@inbounds SWEVER[id, k] += Int32(1)))
    c
end
"SWDIAG: one line `SWE name zone:count ...` per switch that was ever true (cumulative over the whole run); registered with atexit when SWDIAG=1"
function swever_report()
    for id in 1:length(SWNAMES)
        nz = findall(!=(0), view(SWEVER, id, :)); isempty(nz) && continue
        println("SWE ", SWNAMES[id], " total ", sum(Int, view(SWEVER, id, :)), " zones ", join(("$k:$(SWEVER[id, k])" for k in nz), ' '))
    end
end
SWON[] && atexit(swever_report)
"sw for a switch registered per group (ids from `swreg_grp`), group SWGRP[]"
@inline swg(ids::Vector{Int}, k::Int, c::Bool) = sw(ids[SWGRP[] + 1], k, c)
const SWDEC = Dict{Tuple{Symbol,Int},Int}()
let ks = (:sgn, :lim, :up); for kd in ks, id in 0:60; SWDEC[(kd, id)] = swreg(string("dec:", kd, ":", id)); end
    for id in 0:1; SWDEC[(:vis, id)] = swreg(string("dec:vis:", id)); end end
"print the sides of zones ks since the last snapshot and clear"
function swsnap!(stage::Symbol, ks::UnitRange{Int}, jstep, dt)
    SWON[] || return nothing
    io = IOBuffer(); n = length(SWNAMES)
    for id in 1:n
        any(!=(0), view(SWCUR, id, ks)) || continue
        print(io, ' ', SWNAMES[id], '=', join((SWCUR[id, k] == 0 ? '.' : SWCUR[id, k] == 1 ? '1' : '2' for k in ks)))
    end
    fill!(SWCUR, Int8(0))
    println("SWD jstep ", jstep, " stage ", stage, " dt ", dt, String(take!(io)))
    nothing
end
"The full step size Δ of the step being solved (TR-BDF2 solves stages of γΔ, (1−γ)/(2−γ)Δ; `dtime` is the stage size). Set by `step!` and `Trbdf2.step!`; read by StarMaterial's source."
const FULL_DT = Ref(0.0)
"Factor on dtime after a Newton failure in `step!` (TITAN: 0.05; S5 star runs: 0.5, so that dt hovers near the largest step Newton can take instead of dropping 20×)."
const FAIL_TFAC = Ref(5.0e-2)
"Acceptance test of a converged state (Stage 8c): true (and a line in the message stream) if a zone has ρ, T, E_r, Δr or Δm ≤ 0, `TitanCore.posviol`. The attempt then fails like a Newton failure."
const POSREJ = Dict{Symbol,Int}()      # number of attempts rejected by the acceptance test, by what was violated
function posrej!()
    what, k = r(:posviol)
    what === :none && return false
    POSREJ[what] = get(POSREJ, what, 0) + 1
    println(MSGIO[], "  positivity: ", what, " violated in zone ", k, " of the converged state (jstep ", g(:jstep), ", dt ", g(:dtime), "): attempt rejected")
    true
end
"Julia version of subroutine step (step.f), same control flow and arithmetic."
function step!()
    r(:peq)
    s!(:jtry, 1); s!(:jback, 0)
    @label two
    FULL_DT[] = g(:dtime)
    s!(:iter, 1)
    @label three
    newton_linear!(); r(:maxdel); r(:update)
    g(:dmax) <= g(:conv) && @goto seven
    s!(:iter, g(:iter) + 1)
    g(:iter) <= g(:niter) && isfinite(g(:dmax)) && @goto three      # (a non-finite correction is a rejected iterate: no further iterations)
    # failure to converge: reduce timestep
    @label failed
    msg(1)
    s!(:tfac, FAIL_TFAC[])
    s!(:dtime, g(:tfac) * g(:dtime))
    s!(:timen, g(:timeo) + g(:dtime))
    s!(:jtry, g(:jtry) + 1)
    g(:jtry) > g(:ntry) && msg(2)          # Fortran writes, writout, clzfil, STOP
    r(:reset); r(:refresh)
    FIX_CLOCK[] && s!(:timen, g(:timeo) + g(:dtime))
    @goto two
    @label seven
    s!(:lboos, 1)
    newton_linear!(); r(:maxdel); r(:update)
    s!(:lboos, 0)
    posrej!() && @goto failed
    STAGE_HOOK[] === nothing || STAGE_HOOK[](:single, g(:dtime))
    FIX_ENERGY[] && r(:totnrg)              # book with the dt actually taken
    r(:timstp)
    xs = g(:smax) / g(:stol)
    xchek = 1.0e6
    if xs < xchek
        FIX_ENERGY[] || r(:totnrg)
        return nothing
    end
    msg(3, xs)
    s!(:jback, g(:jback) + 1)
    g(:jback) > g(:nback) && msg(4)
    msg(5)
    r(:reset); r(:refresh)                  # (restores tes/tew/tel/teq, so an early totnrg is undone)
    FIX_CLOCK[] && s!(:timen, g(:timeo) + g(:dtime))
    @goto two
end

const LDONE = Ref{Ptr{Int32}}(C_NULL)
ldone() = (LDONE[] == C_NULL && (LDONE[] = Ptr{Int32}(fptr(:portctl_))); LDONE[])

"The step implementation used by titan_step! (TITAN's by default; e.g. DampedNewton.step!)."
const STEPFN = Ref{Function}(step!)

"Julia version of titan_step (one iteration of the titan.f loop). 0 = continue."
function titan_step!()
    st = unsafe_load(ldone()); st != 0 && return Int(st)
    STEPFN[]()
    fcall(:archive_); fcall(:writout_); fcall(:writsty_)
    if g(:timen) >= g(:tmax)
        fcall(:clzfil_); unsafe_store!(ldone(), 1); return 1
    end
    s!(:jstep, g(:jstep) + 1)
    if g(:jstep) > g(:jstepe)
        fcall(:clzfil_); unsafe_store!(ldone(), 2); return 2
    end
    0
end

"""
    run_julia!(; output = nothing, maxsteps = typemax(Int))

Pure-Julia main loop (titan.f without archive/writout/writsty/clzfil): one time step, then
`output(n)`, then TITAN's termination tests (timen ≥ tmax, or jstep > jstepe). No library calls
if every routine in ROUTINES, EOS/OPAC and TitanCore.EDDFAC is a Julia function.
"""
function run_julia!(; output = nothing, maxsteps = typemax(Int))
    n = 0
    while n < maxsteps
        STEPFN[](); n += 1
        output === nothing || output(n)
        g(:timen) >= g(:tmax) && return (n, :tmax)
        s!(:jstep, g(:jstep) + 1)
        g(:jstep) > g(:jstepe) && return (n, :jstepe)
    end
    (n, :maxsteps)
end

"Run to completion with the Julia driver; `callback(n)` after every step."
function run!(; callback = nothing)
    n = 0
    while true
        st = titan_step!(); n += 1
        callback === nothing || callback(n)
        st != 0 && return n
    end
end

# --------------------------------------------- COMMON snapshot / restore
const ALLBLOCKS = sort(collect(keys(TF.BLOCKS)))
snapshot() = TF.BACKEND[] === :julia ? Dict{Symbol,Array}(n => copy(a) for (n, a) in TF.JSTATE) :
                                       Dict(b => copy(TF.blockbytes(b)) for b in ALLBLOCKS)
function restore!(snap)
    if TF.BACKEND[] === :julia
        for (n, a) in snap; copyto!(TF.JSTATE[n], a); end
    else
        for b in ALLBLOCKS; copyto!(TF.blockbytes(b), snap[b]); end
    end
    nothing
end
push!(TF.ON_SWITCH, () -> empty!(SV))

# ------------------------------------------------------- deep-level hooks
const HOOKFUN = Dict{Int,Function}()
const HOOKPTR = Dict{Int,Ptr{Cvoid}}()
_hook_eos()  = (HOOKFUN[1](); nothing)
_hook_opac() = (HOOKFUN[2](); nothing)

"""
    install_hooks!(; eos = f_or_nothing, opac = f_or_nothing)

`f()` is called in place of the Fortran routine whenever any Fortran code calls
eos/opac.  Pass `nothing` to restore the Fortran routine.
"""
function install_hooks!(; eos = nothing, opac = nothing)
    for (which, f, jf) in ((1, eos, _hook_eos), (2, opac, _hook_opac))
        if f === nothing
            ccall(fptr(:titan_set_hook), Cvoid, (Cint, Ptr{Cvoid}), which, C_NULL)
        else
            HOOKFUN[which] = f
            p = which == 1 ? @cfunction(_hook_eos, Cvoid, ()) : @cfunction(_hook_opac, Cvoid, ())
            HOOKPTR[which] = p
            ccall(fptr(:titan_set_hook), Cvoid, (Cint, Ptr{Cvoid}), which, p)
        end
    end
end
fortran_eos()  = fcall(:eos_f_)
fortran_opac() = fcall(:opac_f_)

end # module
