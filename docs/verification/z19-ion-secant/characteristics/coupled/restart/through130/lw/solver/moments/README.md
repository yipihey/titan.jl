# Can the solver take the full proposal at 127?

**Yes, in one controlled replay.** Start at the [checkpoint after
126](../../../growth/checkpoint-126/sha256). The original controller
proposes 1,249,839,744.202878 s. Its first stage stalls after an H₂
refresh. All 300 line search trials in that solve miss descent, with
the largest discrepancy in the [shell 6 LW energy equation](../../../growth/README.md).
Here the same proposal passes both stages, H₂ closure, the local time
error test and the independent radiation checks. No tolerance or
physical rate was changed. All trial outputs here are separate from
Run 66.

## Matched clock

The [independent check](check127/checked.csv) verifies both words of
the clock, input and method digests, checkpoints, angular history and
material iteration accounting. The middle column uses only the
[growth ceilings](../../../growth/README.md) from `5c940226`.
All columns start after the common advance through 126 and end at
the original clock after 128.

| Quantity | Run 66 | Growth ceilings | Alternating solves |
|---|---:|---:|---:|
| Accepted steps | 2 | 4 | 1 |
| Newton rejections | 1 | 1 | 0 |
| Material Newton iterations in accepted attempts | 83 | 150 | 70 |
| All GMRES iterations | 4,664 | 6,387 | 2,057 |
| H₂ transfers excluding cache hits | 12 | 24 | 6 |
| IR calls | 5,800 | 7,994 | 3,539 |

As at [67](../README.md), first solve the full system. Then solve
for the group 3 energies and fluxes at fixed material state with the
angular derivative included. Solve the full system again and check
whether its solution still satisfies the radiation test. Repeat
until both pass. Recompute the H₂ line field as usual. The four
[full solves and rechecks](iter127/verification.csv) used 16+6,
11+6, 12+13 and 2+4 material iterations. None exceeded the original
25 per solve. The 29 restricted solves took **36 additional Newton
updates** with their own linear algebra, beyond the GMRES figures.
In 25 rechecks the zero-update test still required work. For example,
[after the first](iter127/check-1/block.csv) the flux defect was
2.71 × 10⁻¹¹ but the next relative correction was 1.08 × 10⁻⁵,
above the 10⁻⁶ solve tolerance.

The [trial](iter127/cost.csv) took 659 s including 389 s reported
compilation, with 6.75 GB peak process RSS and 42.5 GB cumulative
allocations. The two [reference steps](../../../leg/cost.csv) took
449 s warm with 9.42 GB cumulative allocations. A 56% reduction
in GMRES work does not establish a wall time or memory improvement.
A warm repeated benchmark, reuse of work arrays and a longer time
refinement test are needed.

The [maximum relative changes](check127/matched.csv) in temperature
and density were 8.53 × 10⁻⁶ and 5.68 × 10⁻⁶. Integrated H₂ escape
changed by 2.09 × 10⁻⁵. The absolute adjusted imbalance divided by
escape decreased from 8.00 × 10⁻⁶ to 9.27 × 10⁻⁸. The maximum
[normalized thin flux defect](check127/band.csv) fell from
1.36 × 10⁻⁷ to 2.17 × 10⁻¹¹. Both snapshots pass the bound on
all 71 fully thin faces. The peak pointwise LW energy difference
is 6.50 × 10⁻²⁴ erg cm⁻³, about 5% of the reference peak. The time
discretization also differs. Agreement here is insufficient to
establish the radiation field or the collapse history.

## Why the same method stops at 93

Starting from native step 92, the [first restricted correction](iter93/block.csv)
proposes −1.21 × 10⁻²³ erg cm⁻³ in shell 1. The trial [stops](iter93/reason.txt)
without a checkpoint. To distinguish a bad direction from a negative
endpoint, hold the material at the *recorded final TR solve* and
change coordinates on the fixed grid. Interior shells use
U = E_new + E_old. The trapezoidal stage samples U/2 and the storage
numerator is (U − 2 E_old)V. The last shell retains its endpoint
coordinate because the outer boundary uses it directly. Rate
evaluations only see positive energies. The largest change at the
recorded state divided by the sum of the absolute energy residual
and both storage magnitudes is 7.14 × 10⁻¹⁶. All other rows agree
exactly.

The [signed reconstruction](baseline/endpoints.csv) at 93 converges
in [five corrections](baseline/93/block.csv). In shell 1 the old
energy is 4.380 × 10⁻²³ and the midpoint is 1.257 × 10⁻²³ erg cm⁻³.
The resulting endpoint is **−1.865 × 10⁻²³**. Only shell 1 is
negative. This is one root at fixed material, without a uniqueness
claim. At 67 all reconstructed endpoints are positive and agree
with the direct endpoint coordinates to within 3.7 × 10⁻¹¹ relative.
No signed endpoint is fed into evolution.

## Angular source consistency

At the [four recorded states](baseline/balance.csv) the radiation
energy equation receives q = ρ η + Λ − c ρ κ_E E, in erg cm⁻³ s⁻¹.
Here Λ is net atomic bound–bound and two-photon exchange in group 3.
It is distinct from the molecular H₂ line transport and IR history.
The formal angular solution uses χ = ρ χ_m for transport extinction
and S = (ρ η + ρ σ c E)/(4π D), with D = ρ(κ_P + σ). Its implied
exchange **at the supplied E** is χ(4π S − c E). These expressions
can differ even while the gas and radiation energy rows exchange
equal and opposite power.

For the pinned source see `src/hydro/ResidualAssembly.jl` and
`src/hydro/ZoneResponse.jl` at `7dafa1ed`, plus the group sums in
[AtomSolve](../../../../../../../../../../src/kinetics/AtomSolve.jl).
The [opacity integration](../../../../../../../../../../src/opacity/MultigroupOpacity.jl)
uses the ground-state H scattering subgrid in the harmonic transport
mean but omits that contribution from the smooth LW scattering
mean. The separate [Raman recovery question](../../../../../../../../../../docs/MISSING_PHYSICS.md#lymanwerner-angular-source-and-raman-exchange)
remains open.

* The [integrated material power](summary.csv) ranges from
  4.91 to 5.06 × 10²⁶ erg s⁻¹. The original implied exchange is
  within 5 × 10⁻¹⁶ of zero in units of that power. This measures
  source consistency at one prescribed field, not energy lost
  from the calculation.
* Adding Λ/(4π D) to S gives 248–252 times the material power
  because the transport and source denominators differ. Λ happens
  to be positive in this sample. A net cooling term cannot in
  general be used as an emissivity.
* Holding χ fixed, S* = (c E + q/χ)/(4π) enforces the same
  zeroth moment at supplied E. This sensitivity test requires
  positive S* and changes no rate. It reverses the sign of H/J
  on 73 of 99 thin faces at TR 67 and changes H/J by as much as
  0.507 at the endpoint of 93. Emission, true absorption and
  redistribution still need a physical separation.

The [independent spherical integration](../../../../../../../../../../scripts/lw_chords.jl)
assumes stationary piecewise constant shells, a prescribed source
and zero incident intensity in the LW band. Increasing quadrature
from 8 to 16 points per tangent interval changes H/J for S* by
less than 7 × 10⁻¹¹. The maximum difference from the Bézier sweep
is 0.0146 or smaller and includes the different interpolation.
The outer chord power is a formal solution diagnostic. It does
not measure the evolving luminosity.

At fixed material both [TR](moment/93-2/block.csv) and
[BDF](moment/93-4/block.csv) at 93 converge with S* in five
corrections each. The TR central endpoint becomes positive at
2.12 × 10⁻²⁴ erg cm⁻³. The BDF test uses the original TR history
and recorded TR starting guess. Its normalized gas defect remains
1.90 × 10⁻⁵. At 67 [both](moment/67-1/block.csv)
[stages](moment/67-2/block.csv) exhaust the comparison budget
of eight corrections. Neither is accepted.

## What happens when the material responds at 93?

The [coupled trial](coupled93/verification.csv) uses S* in the
angular sweep and its derivative. It gets past the negative proposal
but [stops](coupled93/reason.txt) in the first material solve. The
initial 15 Newton iterations leave room for ten one-iteration
rechecks. The diagnostic checks the cumulative budget after each
recheck, so it records an eleventh at 26 and rejects the attempt.
There were 22 additional restricted updates. No step or restart
was produced.

In every [recheck](joint.csv) the largest fractional energy change
is in shell 1. The best is 8.34 × 10⁻⁵ on recheck 7. The last
is 2.83 × 10⁻⁴ even with a 3.25 × 10⁻¹⁰ thin flux defect and
1.10 × 10⁻¹³ full weighted residual.

Across **all 40 rechecks** at 93 and 127 the normalized radiation
energy and flux rows, thin flux defect and physical bound pass.
The size of the next correction is the sole failing test in 36
of them. This distinguishes the cost of verifying a weak group
from the original failure of the full Newton search. A small
residual can coexist with an uncertain radiation energy. The next numerical test
should measure the sensitivity of this direction to material
perturbations and time refinement, with the unmodified equations
as a control. Increasing the iteration limit has little support
in these nonmonotone data. Retain the existing acceptance tests.

The [duration and adjoint follow-up](duration/README.md) compares
actual halves and quarters with fixed-material tests. The first
nonzero-radius LW flux row has the largest contribution to the
predicted central energy correction on every recheck at 93.
The [incoming solution test](incoming/README.md) then checks
the full Newton direction before applying it. This passes both
stages at 93 with the matched angular source and reduces work
at 127 with the original source.

## Reproduction

Use the [pinned setup](../README.md#reproduction) through the
creation of the unpacked series and its four native checkpoints.
Use one Julia thread and one BLAS thread. Keep all outputs outside
the archive. To verify existing outputs, run the following from the
verification checkout.

```bash
set -eo pipefail
m="$l/moments"
inputs=("$TABLES" "$Y" "$pin" "$OUT/schedule.csv")
cp -R "$d/growth"/checkpoint-{126,127,128} "$series/"
"${j[@]}" test/check_lw_chords.jl
python3 -B test/check_lw_moments.py "$m" "$l/trace" "$OUT/audit"
cmp "$m/summary.csv" "$OUT/audit/summary.csv"
cmp "$m/joint.csv" "$OUT/audit/joint.csv"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$series" "$m/iter127" "$OUT/check127" iterate 128
diff -r "$m/check127" "$OUT/check127"
```

Regenerate the stage inputs once in a fresh directory. Only
deserialize files generated locally by this command. The two
offline tests use separate Julia processes.

```bash
trace="$OUT/lw-trace"
"${j[@]}" scripts/cloud_stream_newton.jl --lw "${inputs[@]}" "$series" "$trace" 67 93
args=("$TABLES" "$Y" "$pin" "$trace")
"${j[@]}" scripts/stream_lw_midpoint.jl "${args[@]}" "$OUT/baseline" 93 67
"${j[@]}" scripts/lw_moment_test.jl "${args[@]}" "$OUT/moment" 93 67
diff -r "$m/baseline" "$OUT/baseline"
diff -r "$m/moment" "$OUT/moment"
```

Run each coupled experiment from the native reference checkpoint.
The two failures at 93 are expected. Check the actual reason
and retain the partial data. Timing and allocation columns may
vary. These scripts use source substitutions specific to the
pinned revision and refuse incompatible inputs.

```bash
trial=(scripts/cloud_stream_lw_trial.jl --iterate "${inputs[@]}" "$series")
"${j[@]}" "${trial[@]}" "$OUT/iter127" 127
cmp "$m/iter127/steps.csv" "$OUT/iter127/steps.csv"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$series" "$OUT/iter127" "$OUT/repeat127" iterate 128
diff -r "$m/check127" "$OUT/repeat127"
if "${j[@]}" "${trial[@]}" "$OUT/iter93" 93 >"$OUT/iter93.log" 2>&1; then exit 1; fi
if "${j[@]}" scripts/cloud_lw_moment_trial.jl "${inputs[@]}" "$series" "$OUT/coupled93" 93 >"$OUT/coupled93.log" 2>&1; then exit 1; fi
for t in iter93 coupled93; do
    grep -Fx -f "$m/$t/reason.txt" "$OUT/$t.log"
    test ! -e "$OUT/$t/checkpoint-93"
    cmp "$m/$t/block.csv" "$OUT/$t/block.csv"
done
```
