# Does the initial velocity reversal survive density reconstruction?

Run 49 reaches the [Run 47](../README.md) step 32 clock at step 27.
Both end this comparison at 171343864040.43484 s with zero low clock
component. This is 5,429.56 yr from the red dotted output, slightly
longer than the estimated initial sound crossing of the density plateau.
The two runs have **23 common clocks** including zero. The last common
time before the target is step 21 at 632.1 yr. [Paired rows](paired.csv)
use only exact clock matches. The energy columns include every intervening
accepted step of the corresponding run.

| At 5,429.56 yr | Run 47, panel B slopes | Run 49, integrated density |
|---|---:|---:|
| Peak outward speed (km/s) | 0.08505 | 0.01194 |
| Radius of peak outward speed (pc) | 0.001345 | 0.002885 |
| Outward faces | 119 | 125 |
| Central temperature (K) | 218.92 | 257.03 |
| Central density (g/cm³) | 1.518 × 10⁻¹⁸ | 1.935 × 10⁻¹⁸ |
| Temperature range inside the original plateau (K) | 44.89 | 2.44 |
| Peak shell share of positive H₂ cooling | 7.40% | 6.33% |
| Cumulative escaping H₂ energy (erg) | 4.476 × 10⁴⁴ | 4.361 × 10⁴⁴ |
| Cumulative signed energy residual (erg) | −4.10 × 10³⁹ | −2.55 × 10³⁹ |
| Largest accepted step (yr) | 538.1 | 1,600.3 |
| Wall time after first step (s) | 687 | 539 |

In [Run 49](fit/reversal.csv) the first positive face speed is recorded
at 4,800.8 yr, following inward motion at 3,200.5 yr. In Run 47 those
samples are at 124.8 and 83.1 yr respectively. The brackets reflect
sampling intervals. They cannot exclude an unresolved, shorter reversal.
At 632.1 yr face 130 moves at +0.0770 km/s in Run 47 and −0.0237 km/s
in Run 49.
At the final comparison time more faces move outward in Run 49,
but the maximum speed is 7.1 times smaller. On a logarithmic grid
the number of faces is a poor measure of moving mass. The largest
turbulent pressure fraction over all saved frames through this time is
1.55 × 10⁻⁷ in Run 47 and 2.46 × 10⁻¹² in Run 49.

[Run 47](control-impulse.csv) and [Run 49](fit-impulse.csv) endpoint
quadrature estimates of the velocity budget include the change in
dual mass. At face 130 the pressure contributions are +4,892 and
+4,396 cm/s. The artificial viscosity contributions are −4,813 and
−8.86 cm/s. The unclosed parts are −107 and +126 cm/s. These
estimates cannot resolve a contribution smaller than the closure error
reliably. Momentum contributions use the pressure including turbulent
stress and the code's separate tensor viscosity. No viscosity parameter
was changed. A large reduction of the initial impulse is established.
The later evolution depends on the changed gas distribution and the
different adaptive timesteps as well. The accuracy of the remaining
motion needs a refinement check before selecting a preferred start.

## How much gas is involved in the wave?

The remapped gas can readjust even if the initial radial velocity is
everywhere inward away from the origin. A zero count of outward faces
would be a poor acceptance criterion. Integrate complete shells inside
the initial plateau. The last such face is at 0.00906715 pc in both
runs. Both begin with 0.085425 M☉ inside that fixed radius.

| Inside the plateau at 5,429.56 yr | [Run 47](control-wave.csv) | [Run 49](fit-wave.csv) |
|---|---:|---:|
| Net mass gain (M☉) | 0.003433 | 0.002898 |
| Gas moving outward at this instant (M☉) | 0.001644 | 0.013134 |
| Largest outward Mach number | 0.0538 | 0.00701 |
| Kinetic energy of outward motion (erg) | 4.74 × 10³⁷ | 9.67 × 10³⁶ |
| Outward RMS speed over all plateau gas (km/s) | 0.00732 | 0.00332 |
| Velocity at the fixed edge (km/s) | −0.0550 | −0.00857 |

Each shell contributes its density times spherical volume. Use the mean
of the two face speeds and the EOS Mach number saved by the solver,
as in the explorer. With u⁺ = max(u,0), sum m(u⁺)²/2 for the kinetic
energy and divide twice this sum by the **entire** plateau mass before
taking the square root for the RMS speed. These are shell estimates.
They do not include the compressive energy of the wave. Net mass gain
is the difference in enclosed gas mass from the initial frame. A shell
moving outward need never cross the plateau edge.

In Run 49 the sampled edge velocity stays inward, and no exterior
shell has positive mean velocity through this interval. The largest
sampled outward Mach numbers in Runs 47 and 49 are 0.0698 and 0.00701.
The respective peak masses moving outward inside this radius are
0.0560 and 0.0192 M☉. The later peak in Run 49 occurs one sample
before the comparison time. Sparse sampling can miss a peak. Whether
the wave settles and how much it changes the collapse require later
outputs and refinement at fixed initial conditions.

## Verification and reproduction

Use the [two pinned runs](../README.md). The analysis requires Python
3.11 or later, Julia and h5dump. The original [Run 49 checkpoint hashes](fit/prefix.sha256)
identify the verified interval. The prefix checker accepts later
continuation without changing this interval. For a fresh simulation
record a fresh prefix with --extend in a new directory. Timing columns
and hashes are specific to the original run.

```sh
set -eu
m=docs/verification/red/density/matched
python3 -B scripts/cloud_prefix.py "$FIT" 27 "$m/fit"
python3 -B scripts/red_reversal.py "$BASE" 32 --wave | cmp - "$m/control-wave.csv"
python3 -B scripts/red_reversal.py "$FIT" 27 --wave | cmp - "$m/fit-wave.csv"
python3 -B scripts/red_reversal.py "$FIT" 27 | cmp - "$m/fit/reversal.csv"
python3 -B scripts/red_reversal.py "$BASE" 32 --match "$FIT" 27 | cmp - "$m/paired.csv"
python3 -B scripts/cloud_impulse.py "$BASE" 1 32 115 121 130 131 132 | cmp - "$m/control-impulse.csv"
python3 -B scripts/cloud_impulse.py "$FIT" 1 27 115 121 130 131 132 | cmp - "$m/fit-impulse.csv"
julia --startup-file=no --project=. --compiled-modules=existing -O2 -t1 \
  scripts/export_checkpoints.jl "$FIT" "$OUT" --h2-tables "$TABLES" --steps 17,0,19
python3 -B test/check_cloud_replay.py "$FIT" "$OUT" 0 17 19
```

The selected replay used the same line and collision-induced continuum
tables as evolution. All three frames reproduced the live field bytes
and scalar values, with 7,200 independently checked radiation samples.
An intentionally wrong step list failed verification.

## Watch the adjustment in the explorer

In Structure, the signed radial Mach number uses the sign of the saved
mean velocity and the archived |u|/cₛ. In the time history, select
**Maximum signed radial Mach number** or the zone of that maximum.
The history covers the whole grid. A negative maximum indicates inward
flow in all shells. If a shell is missing the entire maximum is unknown.
The selected zone can change between samples. It is not a material path.

With the explorer serving the verified Run 49 prefix and Playwright
available to Node, run the following phone viewport checks.

```sh
node test/explorer_wave.cjs "$RUN49_URL"
node test/explorer_abn02.cjs "$RUN49_URL"
```

The wave check covers 28 time samples and the CSV profiles at steps
0, 26 and 27 (600 shells). Through this prefix there is no outward
motion beyond the plateau, so the positive part of the whole-grid
maximum equals the plateau result from the checkpoint analysis.

## First two accepted steps after restart

The [next two frames](resumed-wave.csv) continue the original trajectory
using the same solver at f88990ef. At 6,184 yr the peak outward Mach
number has fallen to 0.00629. At 7,316 yr every noncentral face is
moving inward again. Gas mass inside the fixed edge is up by 0.00359 M☉
from time zero. These samples establish a return to infall at that time.
They cannot rule out recurring waves or a timestep dependence.

For a new calculation resume the completed step 27 directory once in the
original solver checkout. Keep the same table root and thread settings.

```sh
bin/titan resume "$FIT" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 256 --wall 3600 --until 9467280000000
```

For the archived calculation use the following read-only checks from
the analysis checkout with a fresh temporary file.

```sh
set -eu
m="$PWD/docs/verification/red/density/matched"
(cd "$FIT" && shasum -a 256 -c "$m/resumed.sha256")
wave=$(mktemp)
python3 -B scripts/red_reversal.py "$FIT" 29 --wave > "$wave"
head -29 "$wave" | cmp - "$m/fit-wave.csv"
(head -1 "$wave" && tail -2 "$wave") | cmp - "$m/resumed-wave.csv"
rm "$wave"
```

## Does restarting change the first step after the output cap?

[The independent replay](workspaces.csv) recomputes step 27 from 26
with the original requested time cap, exports a frame and advances to
step 28. A second branch reloads step 27 with new line and Newton
workspaces. The two results and the published step 28 agree exactly,
including the low clock component of −3.814697265625 × 10⁻⁶ s,
the step controller, all state arrays and molecular populations.
Each advance to step 28 used 12 Newton and 27 GMRES iterations. A fresh
workspace used four transfers. Retaining the workspace replaced one
transfer with a cache hit. Both give 6.123301150456374 × 10⁴³ erg of
escaping line energy. This validates a particular restart, so later
regimes need their own checks.

Set SOLVER to f88990ef899d7d68bc3b3cdea4d613c3a2f61d34 with the
archived manifest, FIT to the continued run and TABLES to the verified
table root. Use Julia 1.12.6 and the thread settings of the original run.

```sh
set -eu
out=$(mktemp -d)
p=docs/verification/red/density/matched
python3 -B scripts/cloud_prefix.py "$FIT" 27 "$p/fit"
(cd "$FIT" && shasum -a 256 -c "$OLDPWD/$p/resumed.sha256")
python3 -B scripts/cloud_prefix.py "$FIT" 28 "$out/check" --extend
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/check_cloud_restart.jl "$TABLES" "$FIT" "$out/check/prefix.sha256" 27 "$out/restart"
python3 -B test/check_cloud_restart.py "$out/check" "$out/restart/restart.csv" 27
cmp "$out/restart/restart.csv" "$p/workspaces.csv"
```
