# When does infrared emission reach the cloud surface?

**Keep the three reconstructions experimental for arrival-time studies.**
Near the first centre-to-surface light crossing the archived Run 63 solution
has already lost 7.32% of the integrated excess infrared source through
the surface. Direct integration along the same chords gives 0.354%.
Shortening the steps increases the discrepancy. This is the transient
group 1 radiation calculation. The separately integrated H₂ line escape
is recorded in its own column.

## Measured signal

All six trajectories begin at the same step zero with a uniform incident
bath and zero directional excess. Each advances 4.32470 × 10¹⁰ s on the
same 100 Eulerian shells. The radius is 2.68169 × 10²⁰ cm. The [three
representations](../README.md#what-changes) differ only in how the old
intensity varies along a segment. All interior faces have unit streaming
weight and zero matching correction throughout. The largest face optical
depth proxy is 3.06 × 10⁻⁸. The 23-step constant control reproduces every
archived checkpoint from 1 to 23 by HDF5 dataset comparison.

Percent of cumulative signed source before attenuation, positive outward,
from the [matched clocks](signal.csv). The two rows per time use the
archived and finer schedules. The reference varies slightly with the
recorded source on each trajectory.

| Time in R/c | Steps to final time | Native ray reference | Constant | One segment | Two segments |
|---:|---:|---:|---:|---:|---:|
| 0.66042 | 23 | 0.03415 | 0.4254 | 0.4686 | −0.2951 |
| 0.66042 | 90 | 0.03415 | 1.7666 | 1.8561 | −5.5421 |
| 0.99085 | 23 | 0.35367 | 7.3198 | 7.4079 | 1.4724 |
| 0.99085 | 90 | 0.35367 | 11.3685 | 11.5085 | 4.2471 |
| 4.83468 | 23 | 76.3183 | 76.1690 | 76.1706 | 76.1621 |
| 4.83468 | 90 | 76.1774 | 76.1858 | 76.1918 | 76.1667 |

Negative values indicate inward net power relative to the bath. Total
intensities remain positive. At clock 19 (0.99085 R/c) allowing the
source in each shell to vary freely inside its measured range gives
0.3534–0.3624% on native rays. Dividing each annulus into 16 gives
0.3602% for the prescribed stage sources. The difference between
integrated lab and angular powers is below 1.4 × 10⁻⁷ of the source at
that clock. The error already occurs in the angular transport.

At the very first clock the distinction between lab and ray powers
matters. In the 23-step control the ray integral gives 1.35460 × 10³⁰ erg,
close to the direct 1.35519 × 10³⁰ erg. The lab integral gives
6.83872 × 10³⁰ erg. The signed energy residual alone exceeds this
small signal. The two alternatives also reconstruct spatial variation
from the present source even when the previous means are exactly zero
above the bath. Their first ray integrals have opposite signs.

**Dynamical check.** For each schedule compare both alternatives to
the constant control over every shell at the 23 common times. The
[largest pointwise relative differences](gas.csv) in density, temperature
and H₂ fraction are 1.09 × 10⁻¹¹, 8.39 × 10⁻¹² and 7.60 × 10⁻¹⁵ or less.
The largest absolute radial velocity difference is below 4.59 × 10⁻⁷ cm/s.
This measures sensitivity to reconstruction over roughly 1,370 years
at low density. All three can share a bias. It gives no causal link to
the [later timestep collapse](../../../../../../cliff/README.md).
A future method should retain the time of emission over the light path
and pass the tests below before use in a coupled trajectory.

## Separate the travel time from the gas response

Use the solver's signed emission q per length relative to the incident
bath, including the recorded material response, work and scattering.
At a distance s from the observing surface, light arriving by T must
have been emitted by cT − s in length units. Accumulate the positive
and negative parts of q separately from zero to that cutoff, taking
zero for a negative cutoff. Integrate each resulting primitive along
the ray against exp(−τ) and sum over projected annular areas.

Within each shell split the path at the retarded stage boundaries.
Each primitive is then linear and can be integrated analytically.
The two positive durations per accepted TR-BDF2 step are
γ(1+B)Δt and C₂Δt with γ = 2 − √2, B = (1−γ)²/[γ(2−γ)] and
C₂ = (1−γ)/(2−γ). They give the same integrated stage source as
the solver. Their order defines a temporal approximation. For each
shell, using the minimum and maximum sampled extinction gives upper
and lower transmission bounds, interchanged for negative emission.
The broader envelope also varies q across its sampled range in each
shell. These bounds assume the sampled ranges hold between stages.
They apply to a prescribed source on fixed chords. They do not bound
the full radiation hydrodynamic solution or floating point error.

## Independent switch-on test

Set c = R = 1, zero extinction and unit background. Turn on a steady
uniform isotropic source within radius a, using either the whole sphere
or shells 1–90 (a = 0.0754905). For distance d the fraction remaining
inside is the overlap volume of the emitting sphere and the cloud
displaced by d, divided by the emitting volume. Integrate this fraction
over d from zero to t. The escaped fraction is one minus this time
average. For a native ray with half lengths L in the cloud and l in the
source, directly integrate max(t−s,0) between L−l and L+l. The Python
integration separately recovers both native cases at all 23 clocks.

In the compact case the first possible arrival is 0.92451. At 0.66042
the four methods give 0.455%, 0.517%, −0.844% and −0.198% on the original
grid. The last method restricts both ends of the fitted old profile to
the range of adjacent segment means where available. This bounds the
slope without changing the mean. Even this restriction fails to preserve
the initial background. With four subdivisions of each radial interval
and eight substeps the four results at 0.99085 are 5.112%, 5.265%, 1.744%
and 2.096%. The exact continuum result is 1.055%. The largest absolute
storage plus escape defect is below 7 × 10⁻¹⁶ of emitted energy across
the [entire grid of tests](switch.csv). Conservation alone misses this
timing error.

## Tables and cost

* [Schedule](times.csv) gives the archived durations and two-part clocks.
  In the [sequence](sequence.csv), bins 2 also targets every midpoint.
  The controller can take additional steps to reach those targets,
  balancing the remaining interval when feasible. It took 90 steps.
  The solver uses the same radiation and H₂ acceptance tests throughout.
* [Summary](summary.csv) gives work, central values and maxima over
  matched times. The energy peaks are normalized by cumulative raw
  emission. [Stages](stages.csv) records the two weighted durations
  and integrated energies per step. As in the [parent
  audit](../../README.md#time-and-angular-resolution), check the
  previous accepted history exactly and the reconstructed endpoints
  within 10⁻¹² on the larger of the bath and total intensity scales.
  The largest discrepancy was 9.32 × 10⁻¹⁵. This check is insensitive
  to small errors in the excess.
* [Escape](escape.csv) gives cumulative energies in erg. Raw integrates q,
  net subtracts extinction of the excess and surface uses lab power.
  The gap equals excess scalar storage minus net plus surface minus
  the signed residual. Angular storage uses the two-word histories.
  The signal table divides by raw and uses the midpoint of the two
  extinction bounds. Transport is ray minus native, flux difference
  is lab minus ray and angular difference is native minus parts16.
  In the gas comparison u and w are absolute differences in cm/s,
  the other three are relative to the local control. Indices start at 1.
* [Cost](cost.csv) covers instrumented step calls including tracing.
  Each pair shared a Julia process and compilation, with separate
  checkpoint loads and new solver and line workspaces. First calls took
  364–365 s including about 357–358 s of compilation. The remaining
  22 calls took 101–102 s together. The 90-step schedules took 382–384 s.
  Peak process RSS including compilation was 6.32–6.48 GB. Allocation
  counts in bytes measure cumulative traffic. Each pair used about
  76 MiB of trial files including checks and traces. All six solutions
  used TR-BDF2 throughout with no retries, 177 versus 554 total Newton
  iterations and 70 versus 271 H₂ transfers per trajectory.

## Reproduction

Use the [solver setup](../../README.md#reproduction) for S at
`7dafa1ed`, Run 63 as Y, the through759 manifest as pin, TABLES
and an empty output directory OUT. Only the initial archive and
input tables are needed here. Run from the verification checkout
with h5dump and h5diff available. Use one thread per library.
The three methods were timed concurrently. The commands run them
sequentially and compare the numerical outputs separately from cost.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
dest=docs/verification/z19-ion-secant/newton/infrared/faces/matching/through741/proposal/fit/bath
initial="$OUT/ir-bath"
mkdir "$initial"
awk -F, 'BEGIN{print "step,goal,time_s,time_lo_s,dt_s"} NR>=2 && NR<=24 {print $1 ",1," $2 "," $14 "," $3}' "$Y/solver.csv" > "$initial/times.csv"
cmp "$initial/times.csv" "$dest/times.csv"
for kind in constant shape fit; do
    opt=()
    if [[ $kind != constant ]]; then opt=(--history="$kind"); fi
    "${j[@]}" scripts/cloud_ir_faces.jl --distributed "${opt[@]}" --start=0 \
        --schedule="$initial/times.csv" "$TABLES" "$Y" "$pin" "$initial/$kind" 23 1 2
    for n in 1 2; do
        a="$initial/$kind/bins-$n"
        python3 -B test/check_ir_bath.py "$Y" "$pin" "$a" "$kind" "$n" 23 "$a/final" 1 4 16
    done
done
"${j[@]}" test/check_ir_switch.jl "$Y" "$pin" "$initial/verified.csv"
python3 -B test/check_ir_bath_report.py "$Y" "$pin" "$initial" "$initial/report"
for x in times switch summary signal stages escape gas sequence; do
    cmp "$initial/report/$x.csv" "$dest/$x.csv"
done
python3 -B test/test_ir_retarded.py
"${j[@]}" test/test_cloud_ir_schedule.jl
"${j[@]}" test/check_ir_shape_derivative.jl
"${j[@]}" test/test_cloud_ir_match.jl "$Y"
```
