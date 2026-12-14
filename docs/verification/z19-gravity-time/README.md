# Run 60 from the z = 19 cloud

The new solution starts at zero on `science-gravity-time` commit
`f9eb08e31ea454edcf9b5a154db5689fe619a5a4`. It uses the
[Run 57 inputs](../z19-density/README.md) with the same blue profile,
static halo, core fit, 100 shells, 20,000 solar masses of gas, coupled
H₂ lines, CIA, convection and transient IR. This tests the entire solver
revision including the [gravity work correction](../z19-density/surface/later/trace/window/midpoint/gravity/README.md)
and the radiation midpoint test. The short controlled replay isolates
the gravity change. This calculation shares no evolved state with
that replay or Run 57.

The [red-density crossing](crossing/README.md) records the later
comparison to the measured ABN02 profiles and the onset of central
three-body formation. The trajectory remains experimental.
The [gravity audit through step 92](origin/README.md) compares the
first crossings of 10⁻¹⁵ g/cm³ and the cost of reaching similar ages.
The [three-body heating record](three-body/README.md) extends the
checks through step 110 and tracks the increasing cost of retries.
The [HD comparison](hd/README.md) checks optical depths, relaxation
times and the interpolation between density limits at those states.
The [step 140 audit](retries/README.md) records the cost of Newton
retries and compares the local chemistry and free-fall times.
The [10⁻¹⁴ g/cm³ crossing](formation/README.md) compares both clouds
and tracks the growing three-body binding power through step 157.
The [H₂ line depth audit](line-depth/README.md) bounds all sightlines
through step 167 and checks the onset of line trapping in Run 57.
The [backward Euler audit](fallback/README.md) separates gas, line,
continuum and gravity contributions through step 177.
The [recovery interval](recovery/README.md) follows the return to
TR-BDF2 through step 193 and checks the mobile energy measurements.
The [first thick H₂ line](thick/README.md) crosses unity at step 216
on the formal solver grid. Fixed gas replays check the cooling response
to angular and frequency refinement through step 220.
The [next 30 steps](trapping/README.md) bring five transitions above
unity on the systemic diameter and extend the mobile replay to 250.
The [workspace measurements](storage/README.md) separate the size of
the state and solver arrays from process memory.
The [predominantly molecular core](molecular/README.md) first appears
at step 258. Its inventory inside a fixed radius distinguishes gas
and molecular mass growth from motion of the chemical threshold.

The [H₂ coupling analysis](line-work/README.md) separates the growth
of gas solves per stage from Newton work per solve through step 268.
It tests a radiation predictor on identical initial checkpoints and
then over nine consecutive steps through 274.
The [dissociation audit](dissociation/README.md) follows the reversal
of the central H₂ rate and compares chemical timescales through 288.
The [first candidate protostar](candidate/README.md) appears at step
332. The surface audit through 341 checks persistence, pressure support
and the effect of moving the selected face. The accompanying chemistry
replay quantifies cancellation in the solver and the explorer output.

## First 1,370.415 years

The initial checkpoints agree in every HDF5 dataset and attribute.
The initial force audit matches Run 57 byte for byte. The outward
velocity peak of 0.209 km/s exists at step zero, with 12 outward
faces. The [core history](startup/core.csv) still has 12 outward
faces at step 23. This cloud precedes the red ABN02 epoch.

The [comparison](startup/paired.csv) uses the same 23 durations and
two-part clocks. All 23 steps used TR-BDF2 without a rejection. None
of the [midpoint checks](startup/radiation_midpoints.csv) required a
retry. The [largest changes](startup/end.csv) are 8.23e−10 K in
temperature, 2.30e−12 in fractional density and 1.32e−7 cm/s in
velocity, rounded up. The first shell and its neighbor stay within
1.07e−10 K of each other.

| Integrated quantity | Run 57 | Run 60 |
|---|---:|---:|
| Escaped H₂ energy (erg) | 3.3313054e43 | 3.3313054e43 |
| Signed imbalance (erg) | +2.919e35 | +4.450e35 |
| Absolute step imbalances (erg) | 4.284e35 | 6.214e35 |
| Absolute continuum equation residuals (erg) | 1.874e35 | 1.489e35 |
| Newton iterations | 177 | 177 |
| GMRES iterations | 277 | 293 |

The absolute energy imbalance **increased** by 45% at startup. It is
4.54e−11 of the sum of absolute flux work terms in Run 60. The
continuum diagnostic fell by 21%. The large improvement seen in the
short, late gravity replay cannot be assumed at other epochs. This is
an experimental run. Four production regression checks remain open.

The [solver timings](startup/cost.csv) include 274 s in the first
step with compilation and 89.7 s for the next 22 solves. Peak process
RSS was 6.51 GB including compilation. [Live samples](startup/live.jsonl)
through Funnel matched the central temperature, timestep, frame count
and provenance at steps 0, 6 and 14. The [status](startup/status.toml)
describes the startup stop before resuming from checkpoint 23.

## Repeat

Use the [same environment](../z19-density/README.md) with one Julia
thread, one BLAS thread and Julia 1.12.6 at optimization level 2.
Set SOLVER to the above checkout, TABLES to the v1 data root, RUN to
the Run 57 archive and Z to a fresh path. Use the verification checkout
for analysis. The prefix checks apply to the original artifacts.
A repeat needs its own digest record and timings.

```sh
"$SOLVER/bin/titan" run z19 --cloud-msun 20000 --nz 100 --rtol 0.005 \
  --compatible-gravity-work --h2-tables "$TABLES" --cia --transient-ir \
  --support-msun 72.48364088190752 --every 1 --snap 1 --steps 128 --wall 2400 \
  --until 43247019539.667015 --out "$Z"
h5diff -q "$RUN/ck/ck_000000000.h5" "$Z/ck/ck_000000000.h5"
d=docs/verification/z19-gravity-time/startup
old=docs/verification/z19-density/startup
python3 -B scripts/cloud_prefix.py "$Z" 23 "$d"
python3 -B scripts/abn02_initial.py "$Z" | cmp - "$old/initial.csv"
python3 -B scripts/red_reversal.py "$Z" 23 --core --z19 | cmp - "$d/core.csv"
python3 -B scripts/cloud_cost.py "$d" 0 1 23 | cmp - "$d/cost.csv"
python3 -B scripts/cloud_line_budget.py "$d" | cmp - "$d/lines.csv"
for spec in 000000000:start 000000023:end
do
  f="ck/ck_${spec%:*}.h5"
  python3 -B scripts/compare_cloud_states.py "$RUN/$f" "$Z/$f" | cmp - "$d/${spec#*:}.csv"
done
python3 -B test/check_cloud_startup.py --run run60 "$old" "$d" | cmp - "$d/paired.csv"
"$SOLVER/bin/titan" resume "$Z" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 1024 --wall 14400 --until 2.840184e14
```

Use the resume command once after the first target. Its wall, step
and time limits are computational controls. None defines stellar death.

## Live restart from step 23

The [mobile browser](../../../test/explorer_cloud_live.cjs) reopened
the verified state during compilation and followed two updates on the
public route. It compared the SHA-256 of the entire decoded profile
buffer at each observation with the local solver export through that
frame. The [measurements](continuation/live.jsonl) include every shell
and all 133 stored fields. Reuse counts refer to raw bytes. Transfer
counts cover only the compressed binary response body.

| Step | Frames | Decoded bytes | Reused bytes | Transferred bytes |
|---:|---:|---:|---:|---:|
| 23 | 24 | 1,276,800 | 0 | 308,339 |
| 26 | 27 | 1,436,400 | 1,276,800 | 52,579 |
| 33 | 34 | 1,808,800 | 1,436,400 | 122,280 |

The [independent public check](continuation/public.json) subsequently
verified 36 frames through step 35, including 1,915,200 profile bytes,
diagnostics, H₂ stage energies and continuum budgets. A rerun on a
live calculation will encounter different versions and frame counts.

Through step 33, all original checkpoint digests and history rows
were retained. The [ten resumed durations](continuation/paired.csv)
match Run 57 through 73,142.84 yr. The maximum [temperature change
between runs](continuation/end.csv) is 8.64e−5 K at shell 81. Over
these ten steps the sum of absolute energy imbalances fell from
5.64e37 to 5.51e36 erg. Absolute radiation residuals fell from
8.65e36 to 7.76e36 erg. The [first resumed solve](continuation/cost.csv)
took 327.84 s including compilation. The next nine took 37.91 s total.
A comparison of different solver revisions cannot isolate restart error.

Use a fresh OUT directory. Set URL to the viewer root with the final
slash. The last two commands require live access. The browser test
also needs a growing run with a snapshot after each step.

```sh
d=docs/verification/z19-gravity-time
b=docs/verification/z19-density
python3 -B scripts/cloud_prefix.py "$Z" 33 "$OUT" --extend
python3 -B scripts/red_reversal.py "$Z" 33 --core --z19 > "$OUT/core.csv"
python3 -B scripts/cloud_line_budget.py "$OUT" > "$OUT/lines.csv"
for f in solver diagnostics conservation radiation_budget radiation_midpoints h2_stages lines core
do
  (cat "$d/startup/$f.csv"; tail -n +2 "$d/continuation/$f.csv") | cmp - "$OUT/$f.csv"
done
cat "$d/startup/prefix.sha256" "$d/continuation/prefix.sha256" | cmp - "$OUT/prefix.sha256"
python3 -B scripts/cloud_cost.py "$OUT" 23 24 33 | cmp - "$d/continuation/cost.csv"
python3 -B test/check_cloud_startup.py --run run60 "$b/startup" "$d/startup" "$b/continuation" "$d/continuation" | cmp - "$d/continuation/paired.csv"
file=ck/ck_000000033.h5
python3 -B scripts/compare_cloud_states.py "$RUN/$file" "$Z/$file" | cmp - "$d/continuation/end.csv"
python3 -B scripts/explorer/verify.py "$URL" run60 "$Z"
node test/explorer_cloud_live.cjs "${URL}?run=run60" "$Z"
```
