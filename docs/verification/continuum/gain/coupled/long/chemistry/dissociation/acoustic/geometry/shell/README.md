# Shell-integrated gas gravity on the fixed mesh

Solver revision `943bec28931be9098dab2535eac6293c05e18fdb` adds
`--gravity-weight shell` as an experiment. Keep the nodal default.
The shell choice balances a projected constant-density sphere to
roundoff. Both choices converge on the smooth polytrope and the nodal
choice has slightly smaller velocity drift at all three resolutions.
The [massive checkpoint](../../../../../../../../../late/README.md)
requires a larger work correction with shell gravity on its original grid.

## Two derivatives of the same energy

For a uniform-density shell of mass d between a and b, write x for
the enclosed volume fraction. Define C as the volume mean of 1/r
and B as the volume mean of (1−2x)/r. With inner gas mass m, integrating
−G(m+xd)d/r over x from 0 to 1 gives

    W = −G d [m C + d (C−B)/2].

At a shared radius r, let L be the face potential minus the left
volume mean and R the right volume mean minus the face potential.
Moving the face at fixed shell masses redistributes the gas within
each shell. The derivative of the pair energy is A(ρ_left L + ρ_right R),
where A = 4πr². Dividing by the mean shell mass M gives the inward
acceleration. This reproduces the [v1 force](../README.md).
Transferring mass outwards at fixed radii costs L + R per gram.
At the outer surface the derivative for adding gas is −G[m C + d(C−B)].
The static halo keeps its nodal acceleration and trapezoidal potential.
The [core precision correction](../jump/README.md) applies to both weights.

## What changes on saved states

The [measurements](shell.csv) use the first five interior faces at
steps 310–377 of the [pilot](../../../../../README.md). Each row gives
the outer face of the indicated zone. In cgs units, g is inward
acceleration, jump is transfer cost in erg/g, mdot is mass flux
in g/s positive outwards, and mass is the saved enclosed gas mass in g.
The three powers in erg/s are work = M u g, adv = mdot × jump and
gap = adv − work. The compatible thermal term per adjacent gram is
heat = −gap/(2M). The force_only column retains the nodal transfer cost
with the shell force to isolate the consequence of changing just momentum.

| Face | Nodal | Shell |
|---:|---:|---:|
| 1 | 0.21117 | 0.15837 |
| 2 | 0.09256 | 0.04916 |
| 3 | 0.09371 | 0.00700 |
| 4 | 0.07525 | 0.00918 |
| 5 | 0.07008 | 0.00834 |

Entries are Σ|gap| / Σ(|adv| + |work|). The snapshots have unequal
time intervals. These are unweighted diagnostics of the required
correction before applying it. They cannot measure accumulated energy
error. The [independent check](comparison.txt) finds smaller absolute
thermal corrections for every sample with the paired change. Changing
just the force increases the first-face sum of absolute corrections
from 2.258e−7 to 3.003e−7 erg g⁻¹ s⁻¹. The paired result is 1.974e−7.

At step 377 the first-face heating changes from 6.254e−9 to 5.505e−9
erg g⁻¹ s⁻¹. The [central convective term](../../energy.csv) is
6.770e11 in the same units. Direct thermal compensation is much too
small to account for that signal. Feedback through velocity, density
and convection would require a new trajectory. This replay leaves the
states and mass fluxes unchanged.

The independent calculation differentiates integrated shell energies
at 80 decimal digits. A symmetric transfer of one quarter of the smaller
shell mass is exact for the quadratic mass dependence. The radial test
uses the [earlier fixed-mass derivative](../README.md). Maximum relative
differences are 6.67e−16 for the force and 5.56e−16 for transfer.
Reconstructing the v1 force from cumulative masses agrees within 6.67e−16.
These checks cover the sampled inner halo only.

## Equilibrium, convergence and failed checks

A sphere with ρ = 1 g cm⁻³ and radius 10¹⁰ cm at finite surface pressure
uses analytic volume-averaged pressure on logarithmically spaced shells
with first radius R/32. After twenty implicit 10 s steps the maximum
speed was 1.37e−9 and 2.44e−9 cm/s on 12 and 24 shells. Single 10 s
compression and expansion steps with peak speed 10⁵ cm/s closed energy
to 1.46e−15 relative error or better.

| Shell count | Nodal rms speed (cm/s) | Shell rms speed (cm/s) |
|---:|---:|---:|
| 24 | 189.9820 | 195.4334 |
| 48 | 48.5749 | 49.1521 |
| 96 | 12.2100 | 12.3097 |

The speeds are mass weighted after 100 s on the analytic n = 1
polytrope truncated at 0.8R. Both runs enable compatible work.
Doubling the resolution lowers the drift by nearly a factor of four.

Three initial assertions failed. Two asked for exact equality of
opposing Float64 forces. The [probe](probe.log) found maximum relative
residuals of 5.51e−13 and 7.11e−13, below one machine epsilon when
scaled by the sum of the two gross pressure contributions. The tests
check cancellation with that pressure scale, a separate bound for
gravity arithmetic and exact equality at the stored Float32 precision.

The third failure involved the continuity derivative. In the probe,
jac rows list profile, weight, whether density is fixed, maximum
relative discrepancy, density-row discrepancy and worst equation.
At exactly flat density both weights give 6.244e−4 in the unrestricted
direction. The van Leer slope has no unique derivative there. Holding
density fixed gives errors below 4.44e−9. The full smooth-profile
direction stays below 7.20e−9 for either weight. The suite retains
the 1e−6 threshold for full smooth and fixed-density uniform directions.
The unrestricted flat-profile discrepancy remains visible in the probe.

## Reproduce

Use the analysis checkout for scripts and set SOLVER to a separate
instantiated checkout at the revision above. RUN is the original
100-zone pilot, HERE is this directory and OUT must be fresh. Use
Julia 1.12.6 with one Julia and one BLAS thread. The probe executes
the gravity suite before emitting the diagnostic lines.

```sh
set -e
mkdir "$OUT"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
replay() {
    julia -t1 --startup-file=no --compiled-modules=existing -O0 --project="$SOLVER" "$@"
}
replay "$HERE/probe.jl" > "$OUT/probe.txt"
grep -E '^(momentum|jac) ' "$OUT/probe.txt" | cmp - "$HERE/probe.log"
manifest="$HERE/../../../../../prefix.sha256"
replay scripts/cloud_jump.jl "$RUN" "$manifest" "$OUT/node.csv"
cmp "$OUT/node.csv" "$HERE/../jump/after.csv"
replay scripts/cloud_jump.jl --shell "$RUN" "$manifest" "$OUT/shell.csv"
cmp "$OUT/shell.csv" "$HERE/shell.csv"
python3 -B test/check_shell_work.py "$RUN" "$HERE/.." "$OUT/shell.csv" > "$OUT/comparison.txt"
cmp "$OUT/comparison.txt" "$HERE/comparison.txt"
```

## Driver and explorer

The short check uses analytic cooling. Both the shell run and the nodal
control at d958030 reached 5e6 s after two steps. The shell run had
zero rejected trials and its last error estimate was 2.997e−6.
An unsupported request for shell gravity on the abn02 recipe failed
before directory creation. The first independent frame check failed
because its reader required an H₂ population dataset even for analytic
cooling. It now skips that dataset only when the run explicitly disables
line transfer and has no H₂ table digest.

From each solver checkout with the respective fresh output directory,
run the corresponding command below. Then run the Python checks from
the analysis checkout. The first two checks cover every interior face
at all three saved times. The final check covers the original line
transfer pilot. The checks compare the independent v1 pressure drop or
nodal field plus the integrated halo against stored Float32 acceleration.
All 264 face values matched. The [output](frames.txt) lists weight, step, time in
seconds, face count and whether level populations were read.

```sh
bin/titan run eulerian --out "$SHELL_RUN" --nz 12 --steps 2 --gravity-weight shell --every 1 --snap 1
bin/titan run eulerian --out "$NODE_RUN" --nz 12 --steps 2 --compatible-gravity-work --every 1 --snap 1
python3 -B test/check_gravity_frames.py "$SHELL_RUN" 0 1 2
python3 -B test/check_gravity_frames.py "$NODE_RUN" 0 1 2
python3 -B test/check_gravity_frames.py "$RUN" 0 377
```

## Validation of 943bec2

The complete workflow suite passed 61 checks, including exact managed
continuations with each gravity weight. Integration passed 778 checks,
the solver passed 12,309 and production passed 184. The production
test was paused to share the CPU budget. Exclude its wall time from
performance comparisons. Run in the solver checkout with one Julia
and BLAS thread, Julia 1.12.6, existing compiled modules and -O0.

```sh
for suite in workflow integration solver production
do
  bin/titan test "$suite" || exit 1
done
```

These checks validate the tested fixtures and interfaces. The
shell-weighted force and work still need a coupled collapse and
resolution comparison.
