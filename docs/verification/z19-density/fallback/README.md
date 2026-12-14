# Run 57 and the first backward Euler fallback

Use the original 900a318f run. The [checkpoint hashes](prefix.sha256)
extend the [previous history](../origin/README.md) by 52 accepted
steps through step 144. Only the original cloud feeds later steps.
The refinement and timing replays described below are independent.

## Gas and radiation

Step 144 is at 4.353298 Myr since the initial blue profile. The
[centre](central.csv) is at 686.92 K and 1.024e−14 g/cm³. A fraction
0.07473 of central hydrogen nuclei are in H₂. The net three-body
neutral contribution divided by total net molecular production is
99.89% at the centre and [96.68% integrated by volume](integrated.csv).
These are signed rate ratios at the saved endpoint.

At the centre, the [binding power](binding.csv) of neutral three-body
production rises from 31% of H₂ line losses at step 93 to 68% at
step 124 and 78% at step 144. Integrated over volume it is 14% at
step 144. This energy is already in the equation of state. Do not
add it again to the gas source.

Over steps 93–144 the largest [share of positive H₂ cooling](core.csv)
in any one shell was 10.75% or less. The maximum absolute temperature
difference across the first two shells was 5.52e−10 K or less.
The face at the origin retains r = 0. Its [residual velocity](acoustics.csv)
reaches 3.64e−24 cm/s or less in magnitude. The separate
[fixed-face change](../boundary/README.md) has not been applied here.
At step 144 the pressure moment inside the initial pressure-fit region
is 0.8035 times the magnitude of gravity, with a net inward moment
of 0.1065 in those units. These are radius-weighted force sums over
the enclosed shells, not individual hydrostatic equilibrium tests.

## Cost and controller history

[Steps 93–144](cost.csv) took 3,019 timed solve seconds including
retries. Of that time 1,561 s was on steps with retries, including
their eventual successful attempts. They used 68,923 GMRES iterations
and 311 explicit H₂ transfers. The sum of [absolute step imbalances](lines.csv)
was 2.186e42 erg and cumulative escaping H₂ energy was 9.855e45 erg.

[Step 124](solver.csv) took 209.4 s for 8.17 physical years. After
two Newton rejections the integrator accepted a backward Euler solve.
Its recorded zero error estimate is a placeholder. Steps 125–127
remained on backward Euler and the next 17 saved steps used TR-BDF2.
The largest duration over steps 93–144 was 0.573 local gas free-fall
times or less, evaluated using the final central density of each step.
The earliest of these steps still span millions of central-cell sound
crossings. The lack of a visible wall spike cannot establish temporal
convergence.

The [public read-only route](public.json) matched 145 frames and
7,714,000 bytes of radial profiles. The separate mobile check matched
all 350 cooling values on steps 1–70 and verified the later gaps.

## Replay the one-stage step

The default refinement script requires TR-BDF2. Pass `--allow-be`
to use the accepted integrator on each substep. This explicitly
excludes diagnostics requiring the TR stage. An original one-bin run
must reproduce the entire state, both clock parts, integrator, accepted
Newton count, GMRES work, rejection counts, H₂ escape and full energy
ledger. Use the same initial checkpoint for each subdivision. Preserve
all controller retries and actual substep durations. No temporal
interpolation enters any result.

[All three solutions](replay/resolution.csv) reach the same physical
time including the low part. The first accepted state and all
original energy entries were identical. The table sums absolute
step imbalances so that opposite signs cannot hide a large error.
The resolution CSV also records the signed total.

| Requested intervals | Accepted steps | Newton rejections | Central T (K) | Escaped H₂ (erg) | Absolute imbalances (erg) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 BE fallback | 2 | 648.680335 | 1.94014824e43 | 1.549e40 |
| 2 | 7 TR-BDF2 | 2 | 648.675973 | 1.93680728e43 | 5.579e36 |
| 4 | 8 TR-BDF2 | 1 | 648.675957 | 1.93680726e43 | 8.046e36 |

The [controller history](replay/substeps.csv) shows both refined
schedules started with an accepted eighth of the original duration.
Their first five accepted durations agree. Changing from the original
to the [eight-step result](replay/diff14.csv) changes local
density by at most 4.03e−5 in fractional terms. The maximum
absolute temperature change is 0.004433 K or less at shell 48,
and the largest face-speed change is 1.934 cm/s or less at face 60.
The escaping H₂ energy decreases by 0.1722%. The [seven-step
result](replay/diff12.csv) gives nearly the same change. The
[two refined results](replay/diff24.csv) differ by 5.23e−9 in
relative escaping energy. The schedules overlap too strongly to
infer an order of accuracy. This comparison changes both step size
and integration scheme.

The [replay work](replay/cost.csv) counts 5,076, 7,779 and 7,066
linear iterations respectively. The single-step replay includes
cold compilation. The eight-step result greatly improves energy
closure over this interval at higher total linear cost than the
original. It remains a sensitivity test. No revised state or manually
chosen timestep has been inserted into Run 57.

## Which part of a normal coupled step costs most?

After the fallback, a second process reproduced all state fields at
steps 128–130 from checkpoint 127. Exclude step 128 from the profile
because compilation and cold caches affect it. Neither later step
needed a retry. Combined they advanced 63.76 yr in 80.41 profiling
seconds. Each performed five line transfers and reused a result once.

Of [4,848 step samples](profile/samples.csv), 3,076 included the
Jacobian-vector product (63.4%), 890 included the explicit H₂ transfer
solve (18.4%) and 948 included the thermodynamic response for convection
(19.6%). These are inclusive counts from the named wrapper frames in
the flat profiles. They overlap, particularly for the response inside
the Jacobian product. For this interval the larger opportunity is the
cost of repeated Jacobian products. The [later Run 56 measurements](../../z19-wide/three-body/cost156/README.md)
show why a profile from a single regime cannot set a general line
transport policy.

The [measured steps](profile/cost.csv) allocated 1.98 and 2.18 GB
cumulatively. Garbage collection took about 0.095 s per step.
Peak process RSS including compilation was 6.24 GB. The state occupied
248,088 bytes, the Newton workspace 20.76 MB and the line workspace
2.07 MB. These object sizes exclude other caches and compiled code.
Cumulative allocation is a measure of memory traffic, separate from
resident memory. The local replay-and-profile.tar.gz archive of full
profile trees, flat reports and replay endpoints has SHA-256
`c9935a68e3f81b25396508a0a96473059754951e697947b640b8554c37d286e8`.

## Reproduce

Use the [Run 57 inputs](../README.md), the original managed directory
RUN, the H₂ input directory TABLES and Julia 1.12.6 from SOLVER
at 900a318f. Run from science-red-verification. Choose a new OUT.
The timing and sampling columns depend on the machine and compiler.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=docs/verification/z19-density
f="$d/fallback"
mkdir "$OUT"
p="$OUT/through144"
python3 -B scripts/cloud_prefix.py "$RUN" 144 "$p" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback}/prefix.sha256 | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_cost.py "$p" 92 122 123 124 127 144 | cmp - "$f/cost.csv"
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
python3 -B scripts/red_reversal.py "$RUN" 144 --core --z19 --report-origin > "$p/core.csv"
for name in diagnostics solver radiation_budget h2_stages conservation lines core
do
  awk -F, 'NR==1 || $1+0>92' "$p/$name.csv" | cmp - "$f/$name.csv"
done
python3 -B scripts/cloud_acoustics.py "$RUN" 93 144 | cmp - "$f/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 93 144 | cmp - "$f/central.csv"
for zone in integrated binding
do
  python3 -B scripts/cloud_chemistry.py "$RUN" 93 144 --zone "$zone" | cmp - "$f/$zone.csv"
done
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
r="$OUT/step124"
"${j[@]}" scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$r" 124 1 2 4 --allow-be
python3 -B scripts/refinement_cost.py --allow-be "$RUN" "$r" > "$r/cost.csv"
cmp "$r/resolution.csv" "$f/replay/resolution.csv"
for pair in 12 24 14
do
  python3 -B scripts/compare_cloud_states.py "$r/bins-${pair:0:1}.h5" "$r/bins-${pair:1:1}.h5" | cmp - "$f/replay/diff$pair.csv"
done
"${j[@]}" scripts/profile_cloud_steps.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/profile" 128 130 2.840184e14
python3 -B scripts/cloud_prefix.py "$RUN" 144 "$p"
```

The separate [cooling check](../hd/README.md) uses the original
through-92 prefix to identify its source. Keep that manifest when
testing the live viewer. Its history length increases as the run
continues.
