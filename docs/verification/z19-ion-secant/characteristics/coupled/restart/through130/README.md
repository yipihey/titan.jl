# Run 66 through step 130

The [unmodified continuation](leg/steps.csv) starts at the
[step 120 checkpoint](../through120/README.md). At 4.350529 Myr
the [central gas](checked.csv) is at 676.90 K and 8.922 × 10⁻¹⁵
g cm⁻³. The fraction of hydrogen nuclei in molecules is 0.06532.
This is an experimental thin infrared trajectory with comparison
clocks through 23. Step 130 is an output limit. The earlier
discrepancy with ABN02 remains open. To continue, use the [native
and angular bundle](checkpoint-130/sha256). The [profile archive](cloud.h5)
is for analysis.

## What would the change after a Newton rejection do?

The first branch of the proposed growth rule in `5c940226`
reduces the next cap from 1.00 to 0.90 when an accepted step
required a Newton retry. This branch is independent of the missing
stage counts. Check the first proposal after each such recovery,
keeping all other decisions fixed.

The [12 recoveries](recovery.csv) after 13 Newton rejections through
step 130 all held the accepted duration. The next step accepted
that full duration without any retries in **all 12 cases**.
Changing this cap alone would have shortened each of those proposals
by 10%. The existing controller, physical bounds and configured
duration range all permitted the full duration. The earlier failed
attempt would have happened before this rule applied.

This is a test on recorded states. A shorter proposal might affect
solver work or accuracy, or prevent a later failure. The test does
not predict those effects. The [longer comparison](../../../../timesteps/README.md)
separates changes to growth before a retry, recovery afterwards
and the use of a shared Newton matrix.

In this leg the [attempt history](leg/restart.csv) shows Newton
rejections at 121, 123 and 127 with no error rejections. At 126
the solver used 61 Newton iterations, reported a time error estimate
of 0.00885 and proposed 35% growth. Step 127 halved that proposal.
The [matched replay](growth/README.md) tests the growth ceiling there.
The two stage totals at 126 were 31 and 30. Both growth policies
needed a Newton retry at 127.

## Cost and scope

A [matrix assembly comparison](ir-reuse/README.md) checks exact
reuse of repeated infrared inputs at four recorded material states.

The [ten advances](leg/cost.csv) took 2,275 s on one Julia thread,
including 389 s of compilation. The calculation advanced 239.53 yr
with 483 accepted Newton iterations, 21,206 GMRES iterations across
all attempts, 59 H₂ transfers and nine cache hits. Cumulative
allocation was 73.4 GB. Peak process RSS was 6.53 GB. The [restart
audit](bundles.csv) reconstructed the angular history from stored
sources at both ends of this leg. The final checkpoint contains
74 source intervals with 112,787 angular pieces.

The [binary replay](view/snapshot.json) has 131 frames. Profile
storage is 2,141,104 bytes compressed from 7,493,200. Before the
addition of band fields, the raw profile prefix through 120 agreed
byte for byte. The previous [flux audit](../through120/lw/README.md)
is unchanged over that prefix. The [history](lw/summary.csv) now
covers 11,665 fully thin interior faces. None of the additional 709
samples violates the necessary bound. The previous 20 violations and
the [time refinement failure](../through120/energy/README.md) remain
unresolved. A bound check alone cannot demonstrate local accuracy.
The [Newton exit audit](lw/solver/README.md) reproduces the weak
flux weights at 67 and 93 and tests a radiation solve that retains
the response of the angular field.

The independent frame audit covered 78,000 profile samples and 520
history values. The maximum normalized shell transport defect was
7.19 × 10⁻¹⁶. The sum of absolute adjusted step imbalances relative
to H₂ escape was 7.56 × 10⁻⁷. Both desktop and mobile browser tests
passed. Additional exact replays supply stage counts at 67, 93,
126 and 127. At 127 the total of 2,995 linear iterations includes
2,005 on the discarded attempt. Missing stage counts remain blank.

## How well is central collapse resolved in time?

Run 66 takes steps longer than the endpoint central gas free-fall
time from 65 through 85. The largest ratio occurs at 73. Density
increases by about 58% in that step. Even with an implicit integrator,
such a change in one step calls for comparison at a finer resolution.

| Step | Δt (yr) | Central t_ff (yr) | Δt / t_ff | Δln ρ / (Δt / t_ff) |
|---:|---:|---:|---:|---:|
| 67 | 92,401 | 71,284 | 1.296 | 0.335 |
| 73 | 65,706 | 17,362 | 3.785 | 0.121 |
| 93 | 835.83 | 2,034 | 0.411 | 0.393 |
| 130 | 28.516 | 704.73 | 0.0405 | 0.758 |

The [endpoint records](checked.csv) give gas density ρ in g cm⁻³.
Use t_ff = √(3π / (32 G ρ)), G = 6.67430 × 10⁻⁸ in cgs and
31,557,600 seconds per year. The uniform pressureless gas reference
omits the dark halo and pressure support. The rate uses the finite
change in natural log density in a fixed central volume, including
advection. It does not follow a single fluid parcel. For long steps
the endpoint reference can differ substantially from the initial one.

The explorer links `?run=run66&view=central-step&step=73` and
`?run=run66&view=collapse&step=73` select the two ratios. They
use the scalar log₁₀(ρ / m_H) with m_H = 1.6735575 × 10⁻²⁴ g.
The growth rate requires adjacent steps with consistent clocks and
the same stored outer radius of shell 1. A small change below the
precision of the stored radius or log density can go undetected.
The browser check compares the exported series against the native
densities, starting the density differences at step 2.

## Inspecting the central radiation flux

Open the history selector and choose **LW · central flux mismatch**.
The query `?run=run66&view=lw-centre&step=93` opens the time
history at the first shell's outer face in the combined viewer.
For a standalone export use its own run ID. The trace shows the
measured luminosity minus the luminosity required by the angular
solution, divided by the larger absolute value. Positive luminosity
is outward. Magnitudes above one indicate a reversal. The readout
shows both signed luminosities and the history CSV includes all
three quantities. Gaps indicate a missing face or zero denominator.

The viewer uses the existing Float32 profiles without another
transfer. Small differences can round to zero. Use the
[full precision audit](lw/solver/moments/duration/history.csv)
for precise differences. The test below compares every measurement
and direction against it, including 20 steps with opposite signs,
and checks that changing frames does not move the plot.

## Reproduction

Use the [parent environment](../through120/README.md#reproduction),
the matching pinned solver and the schedule. The saved frame test
and recovery screen can run without advancing the cloud.

```bash
set -eo pipefail
r=docs/verification/z19-ion-secant/characteristics/coupled/restart
n="$r/through96"
z="$r/../fluence/retries"
v="$r/through120"
d="$r/through130"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$d/cloud.h5" "$OUT/read130"
python3 -B test/check_stream_frames.py "$OUT/read130" "$d/view" "$d/lw" "$OUT/test130.csv"
cmp "$OUT/test130.csv" "$d/lw/summary.csv"
python3 -B - "$d/checked.csv" "$OUT/recovery.csv" <<'PY'
import csv, sys
with open(sys.argv[1]) as f:
    history = list(csv.DictReader(f))
assert len(history) == 130

def retries(a, b, key):
    assert int(a['step']) + 1 == int(b['step'])
    count = int(b[key]) - int(a[key])
    assert count >= 0
    return count

with open(sys.argv[2], 'x') as f:
    out = csv.writer(f, lineterminator='\n')
    out.writerow(['step','newton_retries','incoming_s','dt_s','original_s',
                  'proposed_s','following_dt_s','following_newton','following_error'])
    for a, b, c in zip(history, history[1:], history[2:]):
        n = retries(a, b, 'n_reject_newton')
        if not n:
            continue
        assert int(b['step']) > 23 and retries(a, b, 'n_reject_err') == 0
        dt, original = float(b['dt']), float(b['dt_next'])
        assert original == dt and 1e-4 < 0.90*dt < 1e13
        out.writerow([b['step'], n, a['dt_next'], dt, original, 0.90*dt, c['dt'],
                      retries(b, c, 'n_reject_newton'), retries(b, c, 'n_reject_err')])
PY
cmp "$OUT/recovery.csv" "$d/recovery.csv"
```

To repeat the evolution, start with the reconstructed series from
the previous leg. Use its own checkpoint at 120. The full history
and checksums of regenerated files must stay together.

```bash
inputs=("$TABLES" "$Y" "$pin" "$OUT/schedule.csv")
anchor="$OUT/through120/checkpoint-120"
leg="$OUT/leg130"
series="$OUT/through130"
"${j[@]}" scripts/cloud_ir_coupled.jl --ray-rows --checkpoints=130 --resume="$anchor" \
    "${inputs[@]}" "$leg" 128
cmp "$d/leg/steps.csv" "$leg/steps.csv"
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles130.csv" \
    "$leg/checkpoint-121" "$leg/checkpoint-130"
cmp "$d/bundles.csv" "$OUT/bundles130.csv"
python3 -B scripts/stream_series.py "$OUT/through120" "$leg" "$anchor" 130 "$series"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$series" "$OUT/frames130" 130
cmp "$d/checked.csv" "$OUT/frames130/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$series" "$OUT/series130.h5" ray "$pin" 130
h5diff -q "$d/cloud.h5" "$OUT/series130.h5"
"${j[@]}" scripts/stream_lw.jl "${inputs[@]}" "$series" "$OUT/lw130"
"${j[@]}" scripts/cloud_stream_newton.jl "${inputs[@]}" "$series" "$OUT/weak" 67 93
"${j[@]}" scripts/cloud_stream_newton.jl "${inputs[@]}" "$series" "$OUT/late" 126 127
for trace in "$OUT/weak" "$OUT/late"
do
    python3 -B test/check_stream_newton.py "$series" "$trace" "$trace/stages.csv"
done
python3 -B scripts/pack_stream_frames.py --lw="$OUT/lw130" "$series" "$OUT/frames130" \
    "$OUT/view130" "$z" "$OUT/pair120" "$OUT/newton114" "$OUT/weak" "$OUT/late"
python3 -B test/check_stream_frames.py "$series" "$OUT/view130" "$OUT/lw130" "$OUT/lw130.csv"
cmp "$d/lw/summary.csv" "$OUT/lw130.csv"
```

Serve the archive with `bin/titan explore` using the view folder.
With URL set to the displayed address, run the browser checks.

```bash
NODE_PATH=$(npm root -g) node test/explorer_ir_stream.cjs "$URL" "$d/checked.csv" \
    "$z/fixed/check/work.csv" "$n/newton/stages.csv" "$v/newton/stages.csv" \
    "$d/lw/solver/trace/stages.csv" "$d/growth/trace/stages.csv" \
    --centre="$d/lw/solver/moments/duration/history.csv"
```
