# Explorer verification

The [Run 100 live test](../accretion-cost/README.md#live-monitoring)
verifies the binary profiles and incremental history updates on a
phone-sized screen through step 1067.

The [Run 99 interval test](../continuum-work/README.md#explorer-check)
checks the share and peak of GMRES iterations outside accepted stages,
frame changes on a phone and exports against the recorded solver data.

These are diagnostic tests of the Eulerian recipe and a separate saved
stellar fixture. The short cloud run uses analytic molecular cooling.
Neither experiment demonstrates a continuous stellar trajectory.

## Reproduction

From the repository root with the pinned verification manifest, choose
a new output directory. Use one Julia process per calculation.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
D=runs/explorer-check
bin/titan run eulerian --nz 12 --steps 2 --every 1 --snap 1 --out "$D/cloud"
bin/titan resume "$D/cloud" --steps 2 --every 1 --snap 1
bin/titan run eulerian --nz 12 --steps 4 --every 1 --snap 1 --out "$D/continuous"
bin/titan replay massive --steps 0 --out "$D/massive"
julia --startup-file=no --compiled-modules=existing -O0 --project=. scripts/export_checkpoints.jl "$D/cloud" "$D/rebuilt"
for file in frames.f32 frames.json track.csv; do
  cmp "$D/cloud/export/$file" "$D/rebuilt/$file"
  cmp "$D/cloud/export/$file" "$D/continuous/export/$file"
done
julia --startup-file=no --compiled-modules=existing -O0 --project=. docs/verification/explorer/check.jl "$D/cloud" "$D/massive"
python3 -B test/test_explorer_server.py
bin/titan explore "$D/continuous" "$D/cloud" "$D/massive"
```

For the optional Chrome test, use a second terminal with Node and Playwright.
Pass the printed loopback URL and the first run directory. Adding a target
step lets the test wait for live updates after launch.

```sh
NODE_PATH=$(npm root -g) node test/explorer_browser.cjs "$URL" runs/explorer-check/continuous 4
```

## Local experiment

On 12 December 2026, Julia 1.12.6 on arm64 macOS used a local Julia
launcher adding `--compiled-modules=existing -O0` for the run commands too.
Use the same compiler settings when comparing byte digests. The calculation
used a092504, the viewer and browser regression used fc1502a. The supervisor
recorded the source hashes, Julia version and thread count. Its recorded
arguments omit the external launcher's two extra flags.

The split run reached 16,250,000 s at step 4, with central temperature
252.9186571474122 K. Snapshot cadence and checkpoint cadence were one.
The original five frames and the offline reconstruction had identical
bytes for each file below.

| File | Bytes | SHA-256 |
|---|---:|---|
| frames.f32 | 22,080 | d2cb89d2ad2bcbd95dd022b30b415c8329646621ee2456d24115566247c7bcec |
| frames.json | 10,469 | 609e2b16c98cffeac928c51f6dba8ebb8aec1b62984afb79ec7a3ed68b07f619 |
| track.csv | 2,303 | 38476bbe6a70d70d191f68084eca11c5da08e60de6a1e2f389f4bc66f3d87a13 |

A first browser pass saw steps 0 through 4 across the restart. The CSV
comparison exposed loss of negative zero during number formatting. The
writer now preserves its sign. Server tests replace same-sized data at a
rewind, reject reads using stale versions, check process status and verify
that reading leaves the files unchanged.

The original stationary sphere test used a global gravity-based bound of
2.73 × 10⁻¹² cm s⁻² on the residual and measured 3.76 × 10⁻¹² cm s⁻².
That estimate omitted cancellation in the pressure gradient. The new test
propagates pressure roundoff through face area divided by dual mass and
checks the signed sum against the net at every interior face. It changes
no solver tolerances.

The uninterrupted run and its restarted counterpart had identical
frames.json, frames.f32, track.csv, diagnostics.csv and conservation.csv.
HDF5 writes at different times had different object header timestamps
and binary digests. Running `h5diff` separately on each of the five
checkpoint pairs found no differences in datasets or attributes.
Keep the individual file hashes for integrity checking. The recording
regression now requires both reloaded solutions to equal the original
state and configuration, including signed zeros and controller history.

The live Chrome test on the uninterrupted run observed steps 0, 2
and 4 during three-second polling and loaded all five profiles. It
checked all 5,520 binary samples and the five scalar rows, then checked
the 1,104 final profile samples and the history CSV. Polling need not
catch every solver step in real time. The final browser revision d54b87c
repeated the saved-data checks with zoom and the derived momentum ratio.
The face and zone indices differ by one. Zone 1 reports the face between
zones 1 and 2. The outer boundary has a separate equation and is blank.

## Why store the assembled momentum sum?

On the step 6400 fixture the Mach 0.1 core diagnostic ends at face 38.
On faces 2 through 37 the maximum of |net| / |gravity| was
**1.9483 × 10⁻⁸**. Reconstructing the net from the five individually
rounded Float32 components instead gave **4.1062 × 10⁻⁶**. For example,
at face 16 the solver recorded −3.7965 × 10⁻⁷ cm s⁻², while the rounded
components summed to about −0.03125 cm s⁻². Use the assembled net
for cancellation-sensitive questions. The browser export reproduced
the maximum and distinguished the recorded zero at face 20 from the
missing outer boundary value.

The Julia check reads the HDF5 fields and stored boundary without
running another residual. It checks the temperature, density, H₂,
outer mass, outer radius, time, central temperature and Newtonian force
including the existing halo lookup. It passed 107 checks on the cloud
and 111 on the massive fixture. This comparison tests the diagnostic
mapping. It does not independently validate the halo model, long-term
stability, the [gravitational work correction](../gravity/README.md),
or the treatment of line radiation. The fixture's historical ALI
request remains uncoupled.

## Remaining limits

The browser loads a complete binary history for each selected run.
It reuses unchanged binary data across timing updates. The recorder
still rewrites the cumulative scalar index and track on each snapshot.
The four-step test does not bound storage, runtime or browser memory for
a stellar lifetime. Timing comparisons should exclude startup and
separate the diagnostic cost from the solver. Archived frame exports may
lack the momentum fields or exact time. The new local server joins only
managed step histories. Raw profile values remain Float32, and exact
budgets require solver data. Local file versions detect concurrent changes
using filesystem metadata. They do not provide archival authentication.

The step timer on this 12-zone unoptimized uninterrupted calculation
reported 63.15 s on the first step including compilation and 1.03, 0.99
and 1.02 s on the subsequent steps. This excludes frame writing and
the separate energy ledger. Last-step allocations totaled 14,516,288 bytes.
Process peak RSS was 6,652,657,664 bytes including the Julia compiler.
These are local diagnostic measurements, unsuitable for extrapolating
optimized throughput. The [controller measurements](../controller/README.md)
address a 100-zone state separately.

## Linked chart readouts

Run the geometry check on a populated page with the server above. Select
the third run to include a stellar profile with large signed values.

```sh
NODE_PATH=$(npm root -g) node test/explorer_hover.cjs "${URL}?run=run3"
```

On 12 December 2026 the previous page moved charts by up to 362.5 CSS
pixels at a viewport width of 1300 pixels when profile values appeared.
Each header now reserves room for the values independently of the title.
Pointer motion updates only the linked text and guide lines on profiles.
The guide ignores pointer events. Long values can scroll inside the
reserved area without changing the chart geometry.

Through the public Funnel URL the maximum shift was zero for the cloud,
massive and H₂ bounce views (42, 42 and 45 visible canvases). The test
covered radius, mass and zone axes at 1300, 1064, 760 and 375 CSS pixels
in Chrome. It sampled text overflow, guide alignment, repeated changes,
a mouse just inside a canvas edge and touch emulation at 375 pixels.
No sampled readout overflowed. These are browser checks on this machine,
not measurements on physical phones. The separate export and H₂ checks
passed after the change. Run selection in the export test now waits for
the chosen data to load even when the server opens a different run.

## Initial epoch

Managed fresh runs carry the initial recipe in provenance.json. For
known ABN02 recipes the viewer shows the gas epoch and flags comparisons
between the first epoch and red output. A fixture or branch can lack
this information. Do not infer it from the halo or configuration alone.

```sh
bin/titan explore runs/z19-check runs/h2-evolution/grid-lines-200
# In another shell, set URL to the printed address including its final slash.
export NODE_PATH=$(npm root -g)
node test/explorer_epochs.cjs "${URL}?run=run1" run2
node test/explorer_hover.cjs "${URL}?run=run1"
node test/explorer_hover.cjs "${URL}?run=run2"
node test/coupled_explorer.cjs "${URL}?run=run2" runs/h2-evolution/grid-lines-200
```

The epoch warning appeared and cleared on a 375-pixel Chrome viewport
over Funnel. The four-width geometry checks also passed over Funnel,
with zero pixel shift for the initial z = 19 frame (44 charts) and the
200-shell red run (45 charts). The local adapter reproduced 5000 H₂
profile samples and all four recorded step budgets on the latter run.

The history key `logn_c` is log₁₀ of central mass density divided by
the mass of one hydrogen atom, in cm⁻³. Both the legacy run recorder
and ExplorerFrame use this definition. At the first z = 19 frame the
value 3.327018 corresponds to 2123.33 cm⁻³. The initial hydrogen nuclei
density at X = 0.75 is 1592.50 cm⁻³. Particle counts additionally depend
on molecular and ionization state. Matching by `logn_c` matches a mass
density scale.

The Mach 0.1 core runs out from the centre to the last contiguous
interface with speed below 10% of the inner shell sound speed.
The z = 19 trial starts with 16.02 solar masses inside that boundary
and the protostar criterion unmet. The viewer reports the two separately.
The legacy CSV keys `M_star` and `R_star` still refer to this velocity
criterion. See [the surface definitions](../../../src/diagnostics/StellarDiagnostics.jl)
for the additional density, chemical and shock tests.

Open `?run=run57&view=surface` to inspect the first sampled crossing.
For the signed contributions to support, open
`?run=run58&view=forces&step=93&zone=138&field=radiation_support`.
The [linear parcel acceleration comparison](../z19-density/branch-response/stress/README.md)
is available at
`?run=run55&view=convection&step=40&zone=119&field=parcel_pressure_scale`.
It multiplies the recorded density deficit by the local pressure
acceleration and by the magnitude of gravity separately. Opposite
signs flag inward pressure acceleration. Large contrasts lie outside
the linear limit. Both quantities are available in the zone track
and profile CSV.

The structure panel and profile CSV include `static_imbalance`, the
signed sum of pressure (including turbulence), gravity and radiation
divided by the magnitude of gravity at each shell's outer face.
Positive means outward. The history and CSV give the largest absolute
value in the Mach 0.1 core as `core_imbalance` and the first shell
whose outer face attains it as `core_imbalance_face`. An empty core,
zero gravity or an unavailable term in that core leaves a gap.
Compare with the individual terms when gravity is small. Float32
rounding can dominate the sum of nearly cancelling forces. The
momentum rate also includes viscosity and advection, and the velocity
derivative at fixed radius additionally depends on the changing mass.

The history `centre_h2_sum_ratio` compares the sum of the six rounded
central channels with the independently exported net formation rate.
A negative ratio means they disagree on the sign. Use the stored net
when reading the simulation. [Run 57](../z19-density/surface/README.md)
shows that checking the precision of the original rate calculation
is a separate question.

## Signed transport and linked cursor

The [moving background trial](../continuum/README.md) includes inward
and outward comoving flux in a single snapshot. In the last frame, the
luminosity, flux factor and Eddington ratio each have 12 negative and
88 positive cells. Logarithmic axes show magnitude. A dotted line
indicates inward flux, a solid line the outward direction for the
selected run. Zero has no logarithm and the probe preserves zero.

On the published run in Chrome with a 375-pixel touch viewport the
signed test checked both sets of horizontal steps actually drawn on
each canvas and the negative readout at zone 80. The linked cursor
test measured zero displacement of 45 charts on each axis at widths
375, 760, 1064 and 1300 pixels. Across 27 frames, 13,500 stored H₂
samples and all 26 accepted step budgets matched the managed run.

```sh
node test/explorer_signed.cjs "$RUN_URL"
node test/explorer_hover.cjs "$RUN_URL"
node test/coupled_explorer.cjs "$RUN_URL" "$D/z19-bath-motion"
```

## Support and energy scale

The face probe divides pressure and radiation contributions separately
by |gravity|. Each is signed and dimensionless. The plot shows magnitudes
with dotted inward segments. Probe the sign of isolated points. The
ratios are unavailable where gravity is zero or the boundary has no
momentum equation. They use the exported Float32 components. For total
momentum use the separately recorded net, which includes transport and
preserves the solver's cancellation before conversion to Float32.

For coupled runs select `imbalance_per_h2` on the history plot.
The numerator sums recorded signed step imbalances. The denominator
sums absolute step energies in `h2_escaped_erg`, so absorption cannot
cancel emission. Counting begins after the first frame of this run.
A missing or nonfinite entry invalidates subsequent sums. Zero exchange
leaves the ratio undefined. The first frame has no interval. The result
includes rounding in the step records. Use [the independent endpoint
reduction](../../../scripts/h2_interval.jl) to investigate that effect.

With the support panel enabled, the same cursor test measured zero
displacement across 46 charts at all four widths and on all three
profile axes. The coupled test on `z19-bands-200` compared 27 frames,
27,000 line samples and 26 ledger entries, including cumulative ratios.
The five-frame Eulerian replay checked both signed support ratios against
the binary profiles, including their CSV exports and the outer boundary.

## Accepted steps and time resolution

The cost panels retain each complete row of perf.csv even when profile
output is sparse. Hover or tap selects an actual step. The step field
can resolve individual records when multiple points share a pixel.
The frame cursor uses the closest saved profile, which may differ from
the selected performance step. The Step CSV contains all eleven recorded
columns plus t_ff_s, dt_over_t_ff, dt_over_wall and gmres, with the run
identifiers. It uses
the precision of perf.csv, including the recorded central density.

For the [time comparison](../continuum/freefall/time/README.md) the
browser check compared all 59 rows, including the two derived columns,
against the file and G from src/Constants.jl. A separate browser-only
series of 2,401 records includes one step with seven Newton rejections
and an invalid density. The test checks that the retry peak survives
and unavailable time scales stay blank. On a 375-pixel touch viewport
and a 1300-pixel desktop the linked guide moved without redrawing the
cost canvases. The hover test measured zero layout shift for all 48
charts at 375, 760, 1064 and 1300 pixels, on all three profile axes.

For a [local estimate of turbulent travel](../z19-density/branch-response/README.md)
open `?run=run58&view=convection&step=93&zone=138&field=parcel_crossings`.
The value integrates 2|w|/ℓ at a fixed outer face, starting at zero
in the first saved frame of the selected run. A value of one means
half a mixing length. A restarted child has its own time origin.
Missing steps or changed stored radii leave gaps. Track the face over
time or use the profile CSV for all faces. In a 375-pixel mobile
viewport, the history agreed with the independent integration across
107 frames in Run 58 and 86 frames in Run 55.

For the velocity history use `?run=run49&view=wave`. The maximum is
the first largest signed **shell mean** in each saved profile. The
zone is available in the history selector and Track CSV. Incomplete
profiles give gaps. The option requires recorded velocities in km/s
and the known averaging convention. Averaging can hide a reversal
at a single face. Every shell can have a negative mean while one
face is moving outward.

The [checkpoint comparison](../../../scripts/cloud_velocity.py)
reconstructs the Float32 means from the original face speeds and
also finds the maximum over noncentral faces. Both the maximum mean
and the index in the exported history agreed at all 89 Run 49 frames.
In the first 15,000 Julian years the largest shell mean was 19.178 m/s
and the largest face speed was 19.361 m/s, both at step 38.
The same check covered Run 47 and both sides of the Run 54–55
restart at step 27. All 313 exported samples, counting the restart
twice, agreed on step, time in seconds, peak shell mean and zone.
The checkpoints on either side of the restart also gave identical
peak face speeds and indices.

In Run 47 six snapshots in the first 15,000 years have a positive
face velocity while every shell mean is negative. The largest hidden
outward speed is 15.01 m/s at step 18. None of the samples in the
same interval of Runs 49 or 54–55 show this sign discrepancy.
These counts use the checkpoint velocities and the Float32 shell
means from the comparison below.

The [100-shell live check](../z19-density/opaque/README.md) uses
`?run=run57&view=wave`. The optional final `--live` accepts additional
frames after the reference ends. All rows through the last reference
step must still agree. Archived comparisons require equal lengths.

When matching by step, density or core mass, the overlay legend
includes the difference in elapsed time relative to the selected
frame. The [mobile comparison](../z19-density/destruction/README.md#comparing-clocks)
checks both signs against the original solver histories and verifies
the residual clock at equal rounded epochs. Nearest time still
reports its existing offset in seconds.

```sh
check_velocity() {
  python3 -B scripts/cloud_velocity.py "$2" "$3" "$4" > "velocity$1.csv"
  node test/explorer_wave.cjs "${URL}?run=run$1&view=wave" "" "velocity$1.csv"
}
check_velocity 47 "$RUN47" 0 109
check_velocity 49 "$RUN49" 0 88
check_velocity 54 "$RUN54" 0 27
check_velocity 55 "$RUN55" 27 112
sed -n '2p' velocity55.csv | cmp - <(tail -1 velocity54.csv)
```

The [red startup comparison](../red/startup/README.md) illustrates
how a wave can peak between archived profiles. Use `view=steps` to
inspect central temperature and gas density at every accepted step.
The browser checks below verified all 109 steps of Run 47 and 85
steps of Run 55 on 375 and 1300 pixel viewports. Interval exports
recovered temperature ranges of 160.65383 K and 335.84505 K over
their **entire** respective records. Run 55 starts at step 27.
Its full range includes the secular temperature rise during collapse.
Do not compare it with the 15,000 yr startup range. The step file
rounds the physical values. Use original checkpoints for small
temperature differences. A sparse test also covers a repeated
maximum between frames, a missing temperature and a missing step.

Use a completed managed run. For the checks below RUN_URL selects
the same run as the local directory.

```sh
node test/explorer_steps.cjs "$RUN_URL" "$D/z19-time-quarter"
node test/explorer_hover.cjs "$RUN_URL"
node test/coupled_explorer.cjs "$RUN_URL" "$D/z19-time-quarter"
```

## Linear solver work

GMRES is a counter difference across one entire advance, including
rejected attempts. Its source is solver.csv, attached by step to
managed frames. The browser requires the same step and exact time in
seconds in the frame and perf.csv. It shows dots only at matching
observations. Steps without a count are blank in the export and a run
without any matches omits the panel. A genuine zero remains visible.
The speed is simulated seconds per wall second computed from perf.csv.
Managed wall time includes compilation and retries during the advance
and excludes writing outputs. It is stored to four significant digits.

The public viewer passed the step check above on desktop and mobile.
Synthetic cases cover missing profiles, mismatched clocks, zero counts,
six-digit counts and zero durations. For the live 100-shell spectral
run at 375 pixels, steps 246 through 248 showed 306, 6,946 and 265
linear iterations and no chart displacement. The middle step advanced
1.09 × 10⁷ simulated seconds per wall second. With this panel present,
all 56 charts stayed in place across the four widths and three axes.

## Recovery modes in the cost readout

A real change of integrator occurred in the 100-shell control. Step 152
used the backward Euler fallback, 153–155 used backward Euler and 156
returned to TR-BDF2. Only the latter reports the normalized curvature.
The fallback stores zero as a placeholder. Ordinary backward Euler
stores the largest absolute change in log density or log temperature.
The Step CSV retains these original values with their mode. The plotted
curvature excludes both backward Euler modes. The controller field on
the time-history selector is labeled as raw and mode dependent.

On the public viewer, the hover test checked the recovery readouts on
the running control and found zero displacement for 48 charts across
the four viewport widths and three axes above. The step test verified
all 98 accepted steps in the completed 0.00125 run against perf.csv on
desktop and mobile layouts. Both layouts also exercised a fallback and
a backward Euler step in the synthetic series.

## Radiation energy and convective heating

The equilibrium ratio is (T_gas / T_rad)⁴, computed from the difference
of the stored base-ten log temperatures. The probe and CSV use the
dimensionless linear ratio. Equal energies alone do not prove a thermal
spectrum. The line_heating column is −h2_line_net divided by the
density recovered from logrho, in erg g⁻¹ s⁻¹. A positive value heats
the gas. Both derived quantities inherit the precision of the original
Float32 fields.

The stored cv_Q is a signed power per shell. Positive means energy
enters the gas, as in the gas row of ResidualAssembly. The historical
description reversed this direction. The viewer corrects that label
without changing the data. This field evaluates the exchange at the
snapshot with identical old and new states. It excludes time evolution
of the turbulent energy. Mixing diffusivity has a separate plot in
cm² s⁻¹. When cv_heat is present, the per-mass heating panel compares
convective enthalpy flux convergence with line heating. Archived runs
without that field cannot supply the full radial convergence from
rounded, cell-averaged luminosities alone.

On the public viewer the browser test checked 5,520 stored values in
the five-frame Eulerian run and exported 1,104 profile values plus the
derived columns. The coupled test compared both derived fields at all
6,000 zone samples of z19-time-quarter, alongside 30,000 H₂ samples and
59 interval budgets. The running 100-zone control had 50 visible charts
with zero displacement across three profile axes at widths 375, 760,
1064 and 1300 pixels.

## Stationary time histories

The track, photospheric radii and luminosities, and nuclear histories
reuse the last drawn axes and sample coordinates. Moving the cursor
changes the vertical guide and text. A click uses the same nearest
sample, with the first frame winning ties on non-monotone axes.
The nuclear readout preserves signed measurements and shows a dash for
unavailable values. The logarithmic nuclear plot shows positive values.

The browser regression now counts canvas clears during pointer motion
and leave, checks restoration of the selected frame and verifies that
the track click selects the inspected step. It passed on the 343-frame
control locally and over Funnel on the ongoing spectral pilot. The
public version showed zero movement across 55 visible charts on all
three radial axes at 375, 760, 1064 and 1300 CSS pixels. The control
comparison over Funnel checked 171,500 H₂ samples and 342 step budgets.
At pilot step 217, all 218 public frames agreed with the saved scalar
and energy histories for the tested fields, and all 10,812,800 profile
bytes matched the local export. These are Chromium tests with mobile
emulation at the narrowest width.

## Local H₂ history tracks

For the centre and density peak, the track selector now offers the
fraction of hydrogen nuclei in H₂, the neutral three-body to H⁻
production ratio, and the neutral three-body to net rate ratio.
The production comparison requires both channels positive. The net
ratio retains signs and omits zero denominators. Missing fields do
not create tracks. A missing density anywhere makes the peak unknown.
All six quantities are included in the track CSV when available.

The [spectral pilot history](../continuum/gain/coupled/long/chemistry/README.md)
supplies the two test files. A Chromium test on the 375 pixel public
view compared 372 exported values with this history, including both
density peak locations and central measurements at each frame. It
also checked undefined ratios, signs and switching the explanatory
notes. The four-width hover regression still reported zero
displacement for the 55 visible charts. The 199-shell comparison was
briefly suspended during step 52 for these browser checks. Exclude its
wall time from performance comparisons.

```sh
node test/explorer_h2_tracks.cjs "$RUN_URL" central.csv peak.csv
node test/explorer_hover.cjs "$RUN_URL"
```

## Hover during live updates

The cost cursor keeps the pointer position while replacing the dataset.
The browser test reloads the same completed run with the cursor still
over a cost chart and checks that the readout stays put until pointer
exit. When a synthetic history grows from steps 100–2500 to 100–4900,
the same midpoint selects 2500 instead of 1300. The test verified no
vertical displacement in either case. The entire GMRES card disappears
when the run lacks matching counts.

## Heating at the centre and the density maximum

Select the step number on the history axis to separate short steps
late in a collapse. At either site the history selector and CSV now
include convective heating, H₂ line heating and the ratio of equilibrium
radiation energy at the gas temperature to the evolved group sum.
Both heating rates are signed, in erg g⁻¹ s⁻¹, positive into the gas.
The first uses the divergence of the convective enthalpy flux. The
second equals minus the line loss per volume divided by density.
The ratio uses the fourth power of the gas to radiation temperature
ratio. A value of one alone cannot establish a thermal spectrum.
These instantaneous measurements do not sum to a gas energy budget.

The mobile browser test compared 500 chemistry measurements at
steps 281–330 and 60 thermal measurements at the [ten replayed
states](../continuum/gain/coupled/long/chemistry/dissociation/face/README.md).
The thermal comparisons applied the profile's Float32 storage rounding
before arithmetic. All 560 values matched. The hover test measured
zero layout displacement for 58 charts on three profile axes at
375, 760, 1064 and 1300 pixels. These tests used the local server
behind Funnel. The public page matched the tested HTML byte for byte.

```sh
Q=docs/verification/continuum/gain/coupled/long/chemistry/dissociation
node test/explorer_h2_tracks.cjs "$RUN_URL" "$Q/central.csv" "$Q/peak.csv" "$Q/face/convection.csv"
node test/explorer_hover.cjs "$RUN_URL"
```

## Resolving short intervals at late times

Choose **Track → recent time (s)** and set **Last frames** to the
number of saved profiles to show. The initial 12 is a display choice.
Each curve ends at its own zero. The primary run defines the visible
span, including for photosphere and nuclear plots. Use absolute time
for comparisons at the same age. Live refresh moves the origin to the
newest saved frame. An incomplete step after it cannot shift the axis.

The history export includes recent_s, a signed offset from the latest
saved frame. It sums accepted durations backward with compensated
summation, using the step ledger to span sparse snapshots. A saved
duration alone suffices when consecutive frames are available. The
calculation requires the previous timestamp plus the accepted duration
to round to the next timestamp, a strictly increasing clock and agreement
where both sources record a value. Missing or inconsistent intervals
end the trace. Older offsets are blank.

The step export keeps dt_s and adds clock_increment_s (the difference
of consecutive timestamps) and clock_minus_dt_s (that difference
minus dt_s). Use dt_s for accepted rates. The [377-step
pilot](../continuum/gain/coupled/long/chemistry/dissociation/acoustic/README.md#numerical-stop)
has 6.97404546 s of integrated time between steps 350 and 377. The
absolute timestamps differ by 6.921875 s. The last step used
0.00890367419 s and advanced the absolute clock by 0.015625 s.
Plotting the final two absolute times can make the nominal tick
spacing smaller than the smallest representable increment. The
tick generator now constructs a bounded number of positions directly.

Set URL to the selected pilot and RUN to its managed directory. Run
with Node, Playwright and Chrome. The browser tests checked all 378
history offsets and all 377 step records at desktop and touch widths.
They also checked sparse intervals, inconsistent clocks, refresh,
click-to-seek and exports. The hover check measured zero layout shift
across 58 charts at widths 375, 760, 1064 and 1300 pixels.

```sh
node test/explorer_clock.cjs "$URL" "$RUN"
node test/explorer_steps.cjs "$URL" "$RUN"
node test/explorer_hover.cjs "$URL"
```

## Timestep changes and solver work

Pin an earlier frame, then select a later frame and open Run cost.
The interval and its CSV count changes of direction between successive
accepted durations, ignoring plateaus. Step zero has no accepted Δt.
With fewer than two comparisons, the reversal count is unavailable.
The largest relative drop uses the preceding accepted duration as its
denominator. A zero drop has no step number. Output targets can force
short durations, so interpret these counts with the recorded limits.
Newton iterations refer to accepted attempts. Gas solves count the
recorded H₂ stages. A missing stage record leaves the interval total
blank. GMRES includes retries.

The Run 60 mobile test checks the exported counts against the solver
and H₂ ledgers for 136 to 143, 265 to 266 and 454 to 461. These cover
a 70% drop, a single step with 109 Newton iterations in 34 gas solves
and four reversals near the accretion shock. Set URL to Run 60 and
d to the [pinned prefix through 516](../z19-gravity-time/candidate/hot/retries/README.md).

```sh
node test/explorer_interval_energy.cjs "$URL" "$d/conservation.csv" "$d/radiation_budget.csv" "$d"
```

## Zone histories

Run the following test with a fully sampled coupled cloud containing
at least two frames. Use the same managed directory and selected run
in the URL. The test also accepts an active writer.

```sh
node test/explorer_zone.cjs "$URL" "$RUN"
```

On a 375 pixel touch viewport, the test follows zone 2 as the probe
moves, removes a sample in browser memory to verify a gap, reloads the
frames and compares every exported logT and cv_heat value with the
original binary file. Both fields matched exactly on all 378 frames of
the z = 19 pilot and the first 198 frames of the live interface opacity
trial. The live test used the public viewer. The clock and hover tests
also passed on the pilot. Hovering moved none of the 58 charts on any
of the three horizontal axes at widths 375, 760, 1064 and 1300 pixels.

## Hydrogen line transfer

The managed explorer now includes accepted H₂ coupling stages and
transfer counters in Track and History CSV. The [run guide](../../RUNS.md#inspecting-h₂-transfer-and-cooling)
defines each diagnostic. Only complete stages at a saved step with a
matching solver record are shown. TR is blank for backward Euler,
including fallback, and the initial state has no preceding step.
A changed ledger invalidates the saved version even without a new
profile. No additional files are directly downloadable.

The [independent verifier](../../../scripts/explorer/verify.py) checks
the raw stage records. For TR-BDF2 let γ = 2 − √2, B = (1 − γ)² /
[γ(2 − γ)] and C = (1 − γ)/(2 − γ). For each power, multiply the
weighted sum γ(1 + B) P_TR + C P_end by the full accepted duration.
For backward Euler use the endpoint alone. Require the resulting
Float64 energies to match both line entries in the conservation history.
This tests the records and arithmetic of the implementation.

| Cloud | Last step sampled | Transfers | Reuses | Accepted coupling iterations | Max relative mismatch | Max thermal mismatch |
|---|---:|---:|---:|---:|---:|---:|
| Spectral pilot | 377 | 1,544 | 430 | 901 | 9.728e−7 | 4.419e−7 |
| α_t = 0.01 | 299 | 1,184 | 326 | 757 | 7.879e−7 | 3.093e−7 |
| Face opacity | 346 | 1,434 | 402 | 833 | 9.998e−7 | 6.356e−7 |
| First-law trial | 225 | 766 | 251 | 460 | 9.824e−7 | 6.383e−7 |

These prefixes span different physical intervals. All 1,247 steps
match both energies. The maxima are below the configured 1e−6.
The face-opacity trial used fallback at 289 and backward Euler at
290–292. The thermal and relative measures compare cooling against
refreshed transfer, independently of the convective heat flux.

Use Node with Playwright and Chrome. Set URL to the viewer root, RUN
to the selected managed cloud with every step saved, and ID to its
viewer name. Use a saved copy for a reproducible frame count.

```sh
python3 -B test/test_explorer_server.py
python3 -B scripts/explorer/verify.py "$URL" "$ID" "$RUN"
node test/explorer_stages.cjs "${URL}?run=$ID" "$RUN"
node test/explorer_hover.cjs "${URL}?run=$ID"
```

All 16 server tests passed. The mobile check compared all 12 new
columns against source histories on 378 pilot frames locally and
349 face-opacity frames through Funnel. In the pilot, the maximum
hover shift was zero pixels across 58 charts on all three radial
axes at 375, 760, 1064 and 1300 pixels.

## Net H₂ destruction at the centre

Use `?run=run56&view=dissociation`. The Track menu gives shell count,
outer radius in cm and enclosed gas mass in solar units. Starting from
the centre, include consecutive negative net chemical rates. Stop at
the first zero or positive rate. Exclude detached regions and transport.
A missing rate leaves a gap. Radius and mass use the outer face of
the last included shell at the precision of the exported log coordinates.
No crossing between shells is inferred.

The [six-step validation](../z19-wide/three-body/destruction/README.md)
checked the fields against full-precision chemistry and cumulative
shell masses through step 175. The browser test also covers disconnected
negative regions, a zero at the centre, complete destruction across
the mesh and missing values.

## Neutral three-body binding power

Use a URL ending in a slash for the site serving Run 56. Regenerate
the [reference table](../z19-wide/three-body/release/README.md)
from the pinned checkpoints and frame export.

```sh
node test/explorer_binding.cjs "${URL}?run=run56&view=binding" \
  docs/verification/z19-wide/three-body/release/binding.csv
node test/explorer_hover.cjs "${URL}?run=run56"
```

Through Funnel at 375 pixels wide, the central ratios in the history
CSV matched the reference at steps 1–135. For binding power and line
loss per gram the largest relative error was 2.193e−6, within the
change allowed by rounding log density to Float32. The ratio cancels
density before division. Both calculations use the same exported
molecular rates. The test also checked all 300 radial samples at
steps 1, 75 and 135, including selection of the density peak.
All 74 charts showed zero vertical displacement on hover at widths
375, 760, 1064 and 1300 for the radius, mass and shell axes.

## Stage failures in Run cost

Run 63 [steps 626 and 741](../z19-ion-secant/newton/infrared/cliff/retries/README.md)
both reached the angular check after the material equations converged.
The historical `rej_newton` and `rejected_newton` counters include these
failures. The explorer groups them under stage failures. The accuracy
counter includes the midpoint radiation check. The raw counters cannot
reconstruct a failed equation. Keep the original column names in exports.

With the URL ending in a slash, Y pointing to Run 63 and FINE to Run 65,
run the following checks with Playwright available to Node.

```sh
node test/explorer_steps.cjs "${URL}?run=run63&view=steps&step=595" "$Y"
node test/explorer_cold.cjs "${URL}?run=run65&view=convection&step=127&zone=138" "$FINE"
```

Both 375 and 1300 pixel views reproduced the original 759 step records,
including H₂ work, GMRES counts and retry categories. They also passed
the synthetic narrow retry and cursor stability checks. The second test
compared the five coldest-shell histories with 128 binary frames through
step 127 and checked zone selection on a phone-sized display.
