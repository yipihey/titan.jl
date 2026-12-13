# Wide z = 19 control with time-dependent infrared transport

Run 56 starts from the blue curves in [ABN02 Figure 2](../z19.md).
There is no state transfer to or from the [red experiment](../continuum/angular/continued.md).
The red curve samples a later cloud with inward gas velocities. Here
the initial outward flow is in the source data. In particular, the
maximum sampled outward speed is 0.209 km/s **at initialization**.

## What entered the calculation

The [face audit](initial.csv) checks the mass profiles, static halo,
velocities, temperature, species, radiation bath and boundary. The grid
starts at zero with first positive radius 0.03 R☉. Gas mass is 20,000 M☉
within 86.908 pc, enclosing 463,445 M☉ of static dark matter. This
extent includes gas outside the temperature peak, with a maximum
sampled temperature of 1,001 K in shell 96 and 750 K in shell 100.
The original [22.55 pc domain](../z19.md) missed this decline.
The gas mass curve itself extends to 39,815 M☉. The chosen reservoir
retains the last plotted H₂ fraction beyond 11,194 M☉, velocity beyond
19,667 M☉ and temperature beyond 19,987 M☉. Continued inflow at fixed
conditions and the 54.5 K bath are assumptions.

The inner pressure reconstruction retains the signed velocity, T and
H₂ profiles as functions of mass and includes gas and halo gravity.
It is applied once. No nonthermal pressure is inferred from the
three-dimensional averages. The calculation includes convection,
explicit coupled H₂ lines, collision-induced absorption, compatible
gravity work and time-dependent group 1 transport. Unlike Run 55,
the boundary work in the energy audit uses the angular pressure.

## Separating two sources of sensitivity

The fit ends at the first face enclosing the mass at maximum outward
speed (72.48364 M☉, or 0.84104 pc in panel B). At 100 shells this
is face 83 at 1.07517 pc. The [first survey](grid.csv) repeats that
selection on nested meshes. The [second survey](same.csv) fixes the
original physical face and verifies both its radius and mass exactly
at every resolution. Each refinement halves the logarithmic spacing
outside the first sphere. These are initial states only.

| Shells | First enclosing mass (M☉) | Fitted pressure / gravity | Same face, pressure / gravity | Same face, central density (g/cm³) |
|---:|---:|---:|---:|---:|
| 100 | 126.80 | 0.73423 | 0.73423 | 3.4081e−21 |
| 199 | 94.69 | 0.77774 | 0.76957 | 3.4225e−21 |
| 397 | 81.67 | 0.81992 | 0.80018 | 3.4965e−21 |
| 793 | 75.84 | 0.85820 | 0.81406 | 3.5363e−21 |

The fit solves for a common fraction of each gravitational pressure
drop subject to the prescribed enclosed mass. Both the shell weights
and the exterior pressure sample depend on resolution even at a fixed
face. The inferred pressure fraction changes by 0.080 with the face
fixed and by 0.124 when reselecting the face. A single coarse trajectory
does not establish the physical collapse time.

The initial [measured pressure moment](first/core.csv) divided by the
gravity magnitude is 0.73423119. Ten innermost faces give identical
pressures on either side at machine precision. No initial interior
face has inward gas pressure acceleration. Pointwise force balance at
the centre remains unresolved. In the history, core quantities use
the **initial** fit radius. For the velocity diagnostic, split each
current shell mass equally between its faces and sum half that mass
times the squared change of velocity since initialization. This
includes the inner half of the dual cell at the fit edge. It measures
all velocity changes there, including real motion.

## First comparison at 1,370.42 years

The [23 accepted steps](first/solver.csv) reached 43,247,019,539.667015 s
with zero low part, the same time as Run 40. The domain, discretization
and transport differ. This comparison cannot attribute changes to any
one of those differences. All 24 checkpoints passed the [prefix
checks](first/prefix.sha256) and the phone explorer matched every
published diagnostic and all 1,276,800 profile bytes.

The [core history](first/core.csv) records a maximum absolute speed
change of 68.82 cm/s at face 81, including both inward and outward
changes. The support moment falls from 0.73423 to 0.73243. The enclosed
gas mass at the fit radius decreases by 0.06946 M☉. Central temperature
reaches 174.809 K. The two adjacent temperature differences across
the first three shells remain below 1.8e−10 K in magnitude. Shell 95
supplies 15.69% of the positive H₂ cooling at the endpoint. The
outer reservoir is coarsely sampled. These results only test startup.

The [stage reconstruction](first/lines.csv) recovers 3.3313e43 erg
of escaped H₂ energy. The held energy minus escape is −6.45e31 erg.
The total energy imbalance is −9.95e38 erg, or −0.00299% of the
escaped energy. The sum of absolute imbalances is 3.43e39 erg.
The two measures of error have different meanings. Matching the
line powers does not establish closure of the full energy budget.

There were 69 line transfers, 285 GMRES iterations and no rejected
steps. The step driver took 395.36 s, of which 296.09 s were spent
on the first step including compilation. Subsequent steps averaged
4.51 s. [Peak resident memory](first/status.toml) was 6.60 GB
including compilation, still high for 100 shells.

## Reproduction

Use solver `6bb989bcb042146bcce9dcf988691628e89d4d52`, Julia 1.12.6,
the [single-thread environment](../continuum/angular/coupled.md#reproduction)
and verified v1 line and CIA tables. Run the diagnostics from the analysis
checkout. The time target matches the early supported-cloud comparison.

```sh
set -eu
work=$(mktemp -d)
RUN="$work/z19-time-wide"
PATH="$out/bin:$PATH" "$SOLVER/bin/titan" run z19 --cloud-msun 20000 --nz 100 \
  --rtol 0.005 --compatible-gravity-work --h2-tables "$TABLES" --cia --transient-ir \
  --support-msun 72.48364088190752 --every 1 --snap 1 --steps 128 --wall 2400 \
  --until 43247019539.667015 --out "$RUN"
record=docs/verification/z19-wide
for kind in grid same; do
  flag=
  if [ "$kind" = same ]; then flag=--same-face; fi
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
    scripts/z19_support_grid.jl $flag > "$work/$kind.csv"
  cmp "$work/$kind.csv" "$record/$kind.csv"
done
python3 -B scripts/abn02_initial.py "$RUN" > "$work/initial.csv"
python3 -B scripts/red_reversal.py "$RUN" 23 --core --z19 > "$work/core.csv"
cmp "$work/initial.csv" "$record/initial.csv"
cmp "$work/core.csv" "$record/first/core.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 23 "$work/check" --extend
python3 -B scripts/cloud_line_budget.py "$work/check" > "$work/lines.csv"
cmp "$work/lines.csv" "$record/first/lines.csv"
```

For exact file hashes use the [archived run](first/archive.sha256)
in a separate directory. Set RUN to the extracted `z19-time-wide`.
Verify the original prefix before continuing a writable copy. The
next target is the age of the red profile, nine Myr from initialization.
It is a comparison time with no assumption that the cloud reaches it.

```sh
python3 -B scripts/cloud_prefix.py "$RUN" 23 "$record/first"
PATH="$out/bin:$PATH" "$SOLVER/bin/titan" resume "$RUN" --h2-tables "$TABLES" \
  --every 1 --snap 1 --steps 1024 --wall 14400 --until 2.840184e14
```
