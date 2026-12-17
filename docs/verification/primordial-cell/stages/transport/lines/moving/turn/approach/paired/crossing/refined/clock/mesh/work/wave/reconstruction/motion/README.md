# Which equations cost a correction in the moving cloud?

Keep the ordinary 10⁻⁸ scaled convergence test on the Lyman–Werner
(LW) energy equation. It often has the largest residual. In all four
histories through the first accepted step at or beyond 100,000 s,
another equation or the face force still failed whenever LW failed.
Changing only that test would have allowed zero earlier exits along
these recorded paths.

The [200,000 s comparison](late/README.md) extends the stopping test
and finds a later central velocity reversal on the finer molecular grid.

[Attempt ledger](attempts.csv) · [Radiation and chemistry](summary.csv) ·
[Velocity extrema](peaks.csv) · [Face histories](history.csv) · [Spatial differences](rms.csv)

## Four independent restarts of Run 69 at step 260

These are local tests of the [remap](../README.md), each with the same
0.1 mechanical change limit and target of 280,078.94998916204 s.
The comparison stops after bracketing 100,000 s. The target stays
unchanged to preserve the adaptive timestep sequence. All retain six
continuum groups, moving H₂ line transport, gas dynamics and the static
halo. The origin remains fixed at zero. The component experiment omits
convection and turbulence and starts H⁻ and H₂⁺ at zero. It cannot
establish the evolution of the full cloud.

| Grid | Shells | Steps | Retries | Corrections including retries | LW largest including retries | LW alone | Peak velocity at face 1 (m/s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8× T | 205 | 66 | 7 | 549 | 137 | 0 | +265.35 |
| 8× G | 209 | 80 | 9 | 645 | 160 | 0 | +429.12 |
| 4× H₂ | 145 | 40 | 0 | 327 | 82 | 0 | −73.53 |
| 8× H₂ | 205 | 41 | 0 | 333 | 85 | 0 | −63.19 |

The two minmod starts differ only in grading at the inner edge of
the refined region. The H₂ starts reconstruct density, temperature
and the neutral H/H₂ partition while conserving the original species
inventories and gas energy. Only original shells 11–25 are subdivided
in the ungraded runs. Face 1 encloses 2.1672 × 10²⁵ g on every grid.
Velocities are sampled at accepted times through 100,000 s, excluding
the later bracket. Positive is outward. CSV velocities are in cm/s.

All 16 retries on the minmod grids passed Newton and then exceeded
the allowed pressure change. Thirteen were in shell 1. The 205-shell
molecular remap used 39% fewer corrections than minmod with the same
number of shells. Wall time also depends on the cost per correction.
Both the thermal and chemical reconstructions differ in this comparison.
The [matched initial impulse](../README.md#matched-impulse) separates
those changes at a single duration.

All ten original inner faces stayed inward at every sampled time
on both molecular grids. The central shell generated no viscous heat
in any of the four histories. Absence of central viscous heating alone
therefore misses the velocity reversal in the two controls.

For original shells 10–25 the RMS difference in face velocities
between 145 and 205 shells fell from 185.6 m/s for minmod to 40.1 m/s
for the molecular reconstruction. Those numbers use the first samples
after 100,000 s. Across all four lower and upper time pairings, the
ranges were 177.9–205.3 and 37.3–65.3 m/s. Relative shell pressure RMS
fell from 2.95% to 1.32%, with overlapping ranges of 2.75–4.73% and
1.19–4.05%. Pressure uses original shell averages with the fine upper
value as scale. No interpolation across a moving front was used.
The velocity improvement survives the time pairing test. A 40 m/s
discrepancy still warrants spatial and temporal refinement.

## Counting LW limits

For each pre-correction residual above 10⁻⁸, count a candidate only
when row 14 leads and both the maximum of the other normalized rows
and the independent force test pass. Include every coupling pass.
For retries the explorer counts all failing observations, including
a possible terminal failure without an update. Every retry here
completed Newton, so these observations count actual corrections.
The test is a necessary condition, without any assumption about
later iterates or safety of accepting that state.

LW led 464 of 1,854 corrections including retries. The 0.7551–11.2 eV
band led 228 of 231 last corrections across accepted coupling passes.
Across these four runs, the largest cumulative direct modeled LW loss
in one shell was below 1.49 × 10⁻⁹ of hydrogen nuclei. Counting only
increments with final temperatures in 10–10,000 K gives less than
2.85 × 10⁻¹¹. The largest absolute net LW energy transfer in one step
was below 3.36 × 10⁻¹⁰ of the initial shell PV. Gross absorption can
still be large where absorption and emission nearly balance. See the
[energy and chemistry definitions](../../../../../README.md).
Small direct losses cannot bound the response to removing LW.

If LW eventually costs time, test a shortcut in the [predictor](../../../../../../../../../../../../../../../../lw-predictor/README.md).
For each shell bound the unshielded dissociation exposure by Δt times
the larger of the current and proposed unshielded rates. Also accumulate
Δt times the absolute rate change for each skipped update. Require both
bounds to stay within the existing H₂ coupling budget. Keep the usual
positivity, transport, heat and momentum checks and the full coupled
acceptance test. Require the ordinary prediction outside the tested
temperature range or as soon as a bound fails. The [matrix reuse trials](../../../../../reuse/README.md)
target the measured cost directly and include a bright pulse check.
Neither shortcut is enabled in these runs.

## Reproduction and replay

From this checkout, using the [parent environment](../README.md#reproduction)
and a fresh output directory, run

```sh
bash test/verify_ion_motion_front.sh "$OUT"
bin/titan explore --cloud-front "$OUT/view" --port 0
```

The verification checks the earlier evidence and adds only the missing
suffixes in [front.tar.xz](front.tar.xz) (graded steps 44–80, molecular
8× steps 8–41) and the 4× molecular history in [m4.tar.xz](m4.tar.xz).
It verifies the latter's initial gas and bath against the independent
short trial. For new calculations use the [driver revisions and commands](../README.md#reproduction)
with 4 or 8 subdivisions. Each history starts from the same source.

Use `front.html` on the printed server address. Set the cutoff to
100000 s to reproduce the table. “Evolution and numerical checks”
shows when LW leads and when LW alone fails. “Export selected shell”
includes those counts, the two clock words and the direct LW loss.
For the phone and desktop checks, with Playwright and Chromium available,
run

```sh
node test/ion_front_view.cjs "$URL/" "$OUT/motion/history.csv"
```

The browser checks for new data every 45 s while visible. Re-run
`test/publish_ion_mesh.py` as in the verification script to publish
longer verified histories from ongoing calculations. The publisher
compares the old bytes before atomically replacing each file. The
browser verifies matching prefixes with the server, decodes new records
and keeps the last complete display if a request fails. Independent
grids can have different end times. A missing interval is blank.
