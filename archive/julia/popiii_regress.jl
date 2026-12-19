# Regression check for the Population III project: tier-(c) observables of the pure-Julia runs
# (lib/p2_runs/<NAME>_pure/snaps.jls, written by `phase6_run.jl pure NAME`) against the fixed Fortran reference
# reference_runs/metrics_reference_fixed.csv (PORTING_NOTES P4.1), with tierc.jl's tolerances.
# usage: julia --project=env popiii_regress.jl [SOD SUBC SUPC]   → prints a table; exit code 1 on any FAIL
using Serialization, Printf
include(joinpath(@__DIR__, "Metrics.jl")); using .Metrics
include(joinpath(@__DIR__, "SodReference.jl")); using .SodReference
const ROOT = normpath(joinpath(@__DIR__, ".."))
const POS_FRAC = 5e-3; const TEMP_REL = 1e-2; const STEP_REL = 3e-2
# acceptance times as in tierc.jl; other reference times (SOD 0.5: after the wall reflection) are printed as "info"
const ACCEPT_T = Dict("SOD" => (0.1, 0.2), "SUBC" => (5.4e3, 1.7e4, 3.8e4, 6.0e4), "SUPC" => (4.0e3, 7.5e3, 1.3e4))
# steps = length(snaps)-1 (popiii_tests.jl's "steps = n" is one more). The physics references are the fixed Fortran metrics (P4.1, P6; metrics_reference_fixed.csv) and the
# 4000-cell HLLC solution (SOD); the STEP COUNTS and SOD's final time are solver baselines of the pure-Julia code, re-baselined at popiii-proto 361e47e (29 Nov 2026):
#   SOD 396 -> 1938 (t_final 1.106993815 -> 1.100270952), SUBC 587 -> 899, SUPC 713 -> 703 (within 1.4 %).
# Cause (bisected, docs/POPIII_PROTO.md Stage 8): b482bdc (22 Nov, peq predict!: zone widths and masses extrapolated in log, positive by construction) alone takes SOD 397 -> 1862
# and SUBC 587 -> 896 steps (e3a6b8e, the internal-energy-only commit, and everything up to b482bdc^ still give 587); the Bezier source (0a3aec9) adds 896 -> 998 (SUBC), later
# changes bring it to 899. Not a regression: every physics metric below stays within the unchanged tolerances, and SOD is more accurate (relative L1 vs the 4000-cell
# HLLC reference at t_final: rho 8.20e-3 -> 5.66e-3, p 1.09e-2 -> 6.88e-3; at t = 0.5 / 0.8: rho 6.6e-3 / 8.3e-3 -> 6.1e-3 / 6.4e-3).
# The SOD rows at the Fortran reference time 0.5 (after the wall reflection) are "info": the reflected-shock position jumps by 0.65 within 3e-3 of time, so they sample the phase.
const REFSTEPS = Dict("SOD" => 1938, "SUBC" => 899, "SUPC" => 703)
# SOD accuracy vs the 4000-cell MUSCL-Hancock+HLLC reference at the run's final time (SodReference.jl), relative L1 per cell. Limits unchanged (set 4 % above the old values);
# measured at 361e47e: rho 5.66e-3, p 6.88e-3 (u 1.86e-2 is reported only). SOD_TFINAL is schedule-dependent (the run stops at the first step past tmax).
const SOD_L1_MAX = (rho = 8.5e-3, p = 1.15e-2); const SOD_TFINAL = 1.100270952
const OBS = Dict("SOD" => (Metrics.sod_metrics, (:r_shock, :r_contact, :r_head, :r_tail)),
                 "SUBC" => (Metrics.shock_metrics, (:r_shock, :r_spike, :precursor, :width)),
                 "SUPC" => (Metrics.shock_metrics, (:r_shock, :r_spike, :precursor, :width)))
ref = Dict{Tuple{String,Float64,Symbol},Float64}()
for l in readlines(joinpath(ROOT, "reference_runs", "metrics_reference_fixed.csv"))[2:end]
    a = split(l, ","); ref[(a[1], parse(Float64, a[2]), Symbol(a[3]))] = parse(Float64, a[4])
end
nfail = 0
for name in (isempty(ARGS) ? ["SOD", "SUBC", "SUPC"] : ARGS)
    global nfail
    S = deserialize(joinpath(ROOT, "lib", "p2_runs", "$(name)_pure", "snaps.jls"))
    f, posk = OBS[name]; ms = [f(s) for s in S]
    ns = length(S) - 1; dn = ns / REFSTEPS[name] - 1
    okn = abs(dn) <= STEP_REL; okn || (nfail += 1)
    @printf("=== %s: steps %d vs reference %d (%+.2f%%) %s\n", name, ns, REFSTEPS[name], 100dn, okn ? "ok" : "FAIL")
    if name == "SOD"
        s = S[end]; ref4k = sod_reference(4000, s.time); e = sod_l1(s.r, s.rho, s.u, s.p, ref4k)
        okt = abs(s.time - SOD_TFINAL) <= 1e-8; okr = e.rho <= SOD_L1_MAX.rho; okp = e.p <= SOD_L1_MAX.p
        nfail += !okt + !okr + !okp
        @printf("  final t = %.9f (expect %.9f) %s\n", s.time, SOD_TFINAL, okt ? "ok" : "FAIL")
        @printf("  L1 vs 4000-cell HLLC ref at t_final: rho %.3e (max %.2e) %s | p %.3e (max %.2e) %s | u %.3e (info)\n",
                e.rho, SOD_L1_MAX.rho, okr ? "ok" : "FAIL", e.p, SOD_L1_MAX.p, okp ? "ok" : "FAIL", e.u)
    end
    for t in sort(unique(k[2] for k in keys(ref) if k[1] == name))
        b = Metrics.at_time(ms, t); b === nothing && continue
        L = name == "SOD" ? 1.0 : ref[(name, t, :width)]
        for k in keys(b)
            (k == :time || !haskey(ref, (name, t, k))) && continue
            va = ref[(name, t, k)]; vb = b[k]
            d, crit, tol = k in posk ? (abs(vb - va) / L, "|Δ|/L", POS_FRAC) : (abs(vb - va) / max(abs(va), 1e-300), "rel", TEMP_REL)
            ok = d <= tol; acc = t in ACCEPT_T[name]; (ok || !acc) || (nfail += 1)
            @printf("  t = %-8.4g %-10s ref %-14.8g run %-14.8g %s = %.2e %s\n", t, k, va, vb, crit, d,
                    !acc ? (ok ? "info (within tol)" : "info (outside tol)") : ok ? "ok" : "FAIL")
        end
    end
end
println(nfail == 0 ? "ACCEPT" : "$nfail FAIL")
exit(nfail == 0 ? 0 : 1)
