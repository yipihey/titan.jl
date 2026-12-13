# Testing IR storage on an illuminated fixed sphere

The [thermal turn-on test](turnon.md) and [red cloud control](coupled.md)
motivate an optional change to the group 1 angular solve. Keep the
initial gas, regular central sphere, prescribed inflow, incident
blackbody, chemistry, H₂ lines and convection intact. Do not suppress
an outgoing sound wave. A useful test distinguishes the evolution of
that wave from delayed energy errors in the innermost shells.

## Numerical experiment

Use `bin/titan run eulerian --transient-ir` or the corresponding fixed
z19 problem. The option defaults off. The initial lab-frame field must
equal the incident bath. Subsequent checkpoints must contain the angular
history. A stationary checkpoint cannot supply it. On a mesh of n
shells this adds 16 n(n+1) bytes of double precision data per state,
643,200 bytes at n = 200. Each annulus intersects the sphere in inward
and outward half chords. Store each mean deviation from the bath and
its rounding remainder. The mean path is intersection volume divided
by projected area. The central ray bundle turns continuously at its
tangent point. No face flux enters at the origin.

At a stage of length dt solve for Iθ in units of 4πI/c, relative to
the incident bath B. With h = c θ dt and isotropic effective source q,

    dIθ/ds + (χ + 1/h) Iθ = q + Iold/h.

Use the exponential solution to obtain both outgoing and path-mean
intensity. Sum opposing beam differences to form face luminosity.
The energy row and flux constraint use the same lab-frame luminosity,
including advection, pressure work and the incident group edge term.
The source contains the existing continuum, net group losses, scattering
and force work. Scattering and analytic molecular absorption multiply
the difference between evolved energy and angular mean when integrated.
These terms cancel at agreement. Resolved H₂ line escape remains separate.

TR-BDF2 first computes the implicit midpoint and recovers the endpoint
by extrapolation. The second solve uses exactly the same BDF2 history
weights as the hydrodynamics. A negative total directional mean at a
physical endpoint rejects the stage. A negative departure from B is
permitted. Solver retries restore the previous angular history. The
other groups retain their previous moment equations. Static angular
flux factors computed for group 1 are reference quantities only.

## Validation and limitations

Run the following from this checkout with the same single-thread Julia
environment as the [red control](coupled.md#reproduction).

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/test_transient_ir.jl
python3 -B test/test_cloud_states.py
```

On the unit sphere with τ = 1 at t = 0.25, the exact central excess
is 1 − exp(−0.25). Using 64 shells and 4, 8 and 16 equal steps gives
absolute errors 3.0941e−5, 7.7116e−6 and 1.9251e−6 in bath units.
Maximum shell balance errors are below 1e−16 in these tests. The
moving-gas test compares the evolved energy with independently summed
stored means and checks exact continuation with a fresh solver workspace.

For an archived run use `scripts/cloud_prefix.py RUN LAST DIR --extend`
to pin the accepted interval. Run `scripts/cloud_angular_storage.jl RUN
DIR/prefix.sha256 LAST` in the solver project to report the signed gap
(evolved minus angular energy, divided by B) per checkpoint. Compare
shared checkpoint fields with `scripts/compare_cloud_states.py
--transient-ir REFERENCE TRIAL` at equal clocks. Use a separate replay
of the saved medium to test sensitivity to angular and time resolution.

This is a thin-cloud experiment. Isotropic effective emission with the
correct integrated source does not establish angular accuracy for
moving, optically thick matter. Direction-dependent velocity effects,
the diffusion limit, timestep control of angular history, and consistency
of boundary work in the diagnostic ledger still need validation. A
small global energy error cannot establish local accuracy.

## Run 54 compared with Run 53

At 5,429.56 yr the time-dependent calculation preserves the small
startup wave and removes the large shell 2 IR deficit in the stationary
control. Both experiments start from the same red dotted ABN02 profile,
with 200 shells and 20,000 M☉ of gas. These are separate red starts,
not continuations of the low-density z = 19 calculation. The only
[input](transient/initial.csv) change is the transport option. All
48 comparisons of shared initial fields give zero differences. The
inner sphere spans 0 to 0.03 R☉. No velocity or pressure adjustment
has been applied. Gravity work, convection, explicit H₂ lines, HD,
collision-induced absorption and the halo are retained.

| Final measurement | [Run 53](coupled.md) | [Run 54](transient/settling.csv) |
|---|---:|---:|
| Peak outward face speed (m/s) | 11.94019767 | 11.94019767 |
| Peak face, counted from first noncentral face | 121 | 121 |
| Maximum outward shell Mach number in plateau | 0.007006 | 0.007006 |
| Centre minus shell 2 temperature (K) | −9.78e−12 | −1.24e−10 |
| Largest fraction of positive H₂ cooling | 6.3333% | 6.3333% |
| Shell 2 evolved IR excess / B | −7.29290e−5 | +2.3145882e−7 |
| Shell 2 evolved minus replay / B | −7.31605e−5 | +1.78242e−13 |

The [outward velocity maximum](transient/speed.csv) first appears on
face 123 at step 26 and moves **inward** to face 121. The propagation
estimate from just two samples is −1.30 km/s. Allowing half a face
spacing in the location of each peak gives −1.96 to −0.65 km/s. The
mean inward acoustic characteristic is −1.68 km/s. This is compatible
with a small acoustic readjustment. The [grid study](../../red/density/space/wave/README.md)
still matters for its amplitude. At equal final clocks the
[largest change](transient/state-27.csv) in any gas temperature is
9.53e−8 K rounded up. No single shell holds more than 6.46% of
positive H₂ cooling at any output. This interval ends well before
the [late split](../../red/density/settling/README.md).

### Two separate storage checks

* [Stored means](transient/storage.csv) at every checkpoint give the
  same IR energy as the evolved moment within 1.50e−13 B over all
  200 shells. The final signed gap in shell 2 is −2.92e−14 B.
* The [offline calculation](transient/ir-audit.csv) sweeps through
  saved matter histories. It uses the same path kernel but separate
  history, endpoint material coefficients and backward Euler steps.
  It omits gas motion and cannot test back reaction. The final signed
  gap of +1.78e−13 B is smaller than the +2.12e−12 B change under
  combined replay refinement. The first four gaps exceed their
  corresponding refinement shifts, with a maximum gap of 3.30e−11 B
  at step 3. This comparison supplies no rigorous error bound.
  The HD contribution at the end is +2.31443e−7 B. The extraction
  checks the actual IR line loss against HD plus atomic rates in
  every shell. It adds no resolved H₂ luminosity to that source.

### Boundary work and restart

Steps 1, 3, 26 and 27 reproduced bit for bit when initialized separately
from the preceding checkpoints with fresh workspaces, including all
angular means, rounding tails and controller state. The terminal step
uses the same target clock. See the [central rows](transient/radiation.csv)
and [outer pressures](transient/work.csv) at both stages.

The diagnostic energy ledger assumes isotropic pressure E/3, whereas
the solver uses fE. At the origin the area vanishes. Compute the outward
correction A u (fE − E/3) per group at the outer face and integrate it
with the accepted TR-BDF2 weights. The [correction](transient/work-summary.csv)
at step 27 is −3.295e37 erg, about 21% of the reported signed imbalance
and −6.47e−7 times the escaped H₂ energy. Including this difference
alone changes the imbalance from −1.568e38 to −1.897e38 erg. The
diagnostic therefore needs correction even in a nearly isotropic
bath. This comparison leaves the simulation and recorded ledger intact.
The unadjusted sum is −2.498e39 erg over 4.361e44 erg in escaped H₂.
Only four steps have been audited for this boundary term.

### Cost and scope

The [27 accepted steps](transient/solver.csv) took 769.74 s in the
step driver, with no retries. The first took 305.83 s including
compilation. Subsequent steps averaged 17.84 s versus 17.93 s in Run
53. Neither difference establishes a speedup. Total elapsed time
including initialization and output was about 915 s. [Peak process
memory](transient/status.toml) was 6.81 GB including Julia compilation.
The last step allocated 451 MB cumulatively, versus 328 MB in Run 53.
This allocation increase warrants profiling. The complete uncompressed
run occupies 31,562,184 bytes including source and 28 checkpoints.
The [local archive digest](transient/archive.sha256) covers that run.
External H₂ and CIA tables are separate inputs.

The explorer served all 2,979,200 profile bytes and the pinned comparison
through the phone URL. The mobile test at 375 × 812 checked both new
tracks, unavailable initial values and CSV exports against the audit.

### Reproduce the comparison

Use the [single-thread environment, Julia manifest and wrapper](coupled.md#reproduction)
from Run 53. Set CONTROL to its archived run directory and SOLVER to
0757d84eff4e53f2986aaeebe3f0e2b902129bc6. Run from the analysis
checkout. TABLES must identify the verified v1 line and CIA inputs.
Use a fresh directory for a calculation. The replay checks against
the saved checkpoints require the archived run and its own digests.

```sh
set -eu
work=$(mktemp -d)
RUN="$work/red-time-ir"
PATH="$out/bin:$PATH" "$SOLVER/bin/titan" run eulerian --red-density \
  --cloud-msun 20000 --nz 200 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --cia --transient-ir --every 1 --snap 1 \
  --steps 128 --wall 2300 --until 1.7134386404043484e11 --out "$RUN"
"$SOLVER/bin/titan" status "$RUN"
```

Confirm step 27 and the exact two-part clock before comparing.
For an archive check set RUN to the extracted red-time-ir directory.
Keep p separate from the original input and the simulation output.

```sh
p="$work/record"
python3 -B scripts/cloud_prefix.py "$RUN" 27 "$p" --extend
for k in 000000000 000000027
do
  python3 -B scripts/compare_cloud_states.py --transient-ir \
    "$CONTROL/ck/ck_$k.h5" "$RUN/ck/ck_$k.h5" > "$work/state-$k.csv"
done
python3 -B scripts/red_reversal.py "$RUN" 27 --settling > "$work/settling.csv"
python3 -B scripts/red_wave_speed.py "$RUN" 27 > "$work/speed.csv"
run_solver() {
  julia --startup-file=no --compiled-modules=existing -t1 --project="$SOLVER" "$@"
}
run_solver -O0 scripts/cloud_angular_storage.jl "$RUN" "$p/prefix.sha256" 27 > "$work/storage.csv"
run_solver -O0 scripts/cloud_ir_medium.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$work/gas" 27
run_solver -O2 scripts/cloud_ir_history.jl "$work/gas/medium.csv" "$work/replay"
python3 -B scripts/cloud_ir_audit.py "$work/replay" "$p" --storage "$work/storage.csv" > "$work/ir-audit.csv"
run_solver -O2 scripts/replay_cloud_radiation.jl --until 1.7134386404043484e11 \
  "$TABLES" "$RUN" "$p/prefix.sha256" "$work/restart" 1 3 26 27
python3 -B scripts/cloud_boundary_work.py "$p" "$work/restart" > "$work/work-summary.csv"
bin/titan explore "$RUN" --ir-replay "$RUN" "$p/prefix.sha256" "$work/ir-audit.csv"
```

The live checks used two separate restart batches (1, 3 and 26, 27).
Check the served run in a second terminal with the same paths and
the actual URL and run identifier.

```sh
python3 -B scripts/explorer/verify.py "$URL" "$NAME" "$RUN" \
  --ir-replay "$p/prefix.sha256" "$work/ir-audit.csv"
```

### Continuation

See [the first 51 additional steps](continued.md) for a comparison of
the wave with the temperature and infrared structure of shells 1–3.

Run 55 starts from the verified step 27 of Run 54. It has a different
directory so the comparison interval stays immutable. The copied
parent file matches byte for byte. The newly written initial HDF5
container has different bytes. Loading both states and configurations
with the original solver and checking `isequal` gives exact agreement
including all state, chemistry, angular data and controller fields.

```sh
PATH="$out/bin:$PATH" "$SOLVER/bin/titan" branch "$RUN" --out "$work/red-time-late" \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 192 --wall 3300 \
  --until 7.642091454769531e12
```

The target is the high part of the last Run 49 clock. Its low part
was +0.000247955322265625 s. Check the actual two-part times before
asserting equality. Reaching this time would test the delayed
temperature split. It would not establish a complete collapse.

To follow the wave without resetting the clock or the initial plateau mass,
set LAST to an absolute step number with a complete frame and checkpoint
in the continuation. This command checks parent hashes and solver inputs.
It also runs h5diff on both HDF5 states at the join, including the angular
data and controller. The shared checkpoint is counted once.

```sh
python3 -B scripts/red_reversal.py "$RUN" "$LAST" --settling \
  --continuation "$work/red-time-late" > "$work/continued.csv"
```
