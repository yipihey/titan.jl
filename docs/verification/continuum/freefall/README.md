# One initial dynamical time at z = 19

This is a **development trial** from a fresh first-epoch cloud.
Its source is `a120310` on `science-cloud-trial`. It combines the
[boundary and initial dipole experiments](../README.md), the
[thin H₂ weights](../cost/README.md) and compatible gravity work.
It uses the first-epoch gas mass and velocity profiles with the static
dark matter halo. See the [input reconstruction](../../z19.md) for
the central density discrepancy and assumed ionization.

Use the pressureless free-fall time of a uniform sphere as an elapsed
time for comparison. With initial central gas density
ρ = 3.5535202791908965e−21 g cm⁻³ and G = 6.67430e−8 in cgs,
√[3π/(32 G ρ)] = 35239384443425.62 s or 1.11667 Myr.
This sets the reporting horizon. Pressure gradients, dark matter,
infall and energy exchange can all change the actual collapse time.
No milestone is inferred from reaching the horizon.

Use Julia 1.12.6, the [verified external line tables](../../h2/tables.toml)
and the environment in the [run procedure](../../h2/evolution/README.md).
Set T to the absolute line data root and D to the output parent.
The worker ran with `--startup-file=no --compiled-modules=existing -O2 -t1`.
To reproduce those flags with the launcher, put a temporary Julia
wrapper first on PATH for this invocation.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export WORKER_JULIA="$(command -v julia)"
worker_dir=$(mktemp -d)
printf '%s\n' '#!/bin/sh' 'exec "$WORKER_JULIA" --compiled-modules=existing -O2 -t1 "$@"' > "$worker_dir/julia"
chmod +x "$worker_dir/julia"
PATH="$worker_dir:$PATH" bin/titan run z19 --nz 100 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 256 --until 35239384443425.62 --out "$D/z19-freefall-100"
```

The step budget limits computational cost. Distinguish a budget stop
from a numerical failure and from reaching the requested physical time.
The worker records its settings in latest.toml. Only use the same
checkout, runtime and inputs for an exact resume. Changing the physics
or initial state requires a new experiment. The incident-field
prescription needs the [attenuation check](../sightlines/README.md)
at later epochs. This run does not validate that prescription for a
shielded core or a stellar source.

A second trial at the same revision uses the [outer spacing of the
200-shell grid](../grid/README.md) with 100 shells. The central sphere
extends to 4.050044147366567e14 cm, approximately 27 AU. This is a
sensitivity experiment restricted to the early cloud. The smaller
central cell in the first calculation remains essential for later
stellar structure. Both runs start from new initial states.

```sh
PATH="$worker_dir:$PATH" bin/titan run z19 --nz 100 --inner-rsun 5821.538231086052 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 256 --until 35239384443425.62 --out "$D/z19-freefall-outer"
```

## Check at 226,380 yr

The 100-shell reference trial reached [step 42](step42/latest.toml)
at 7.144017782260681e12 s. The central density rose from
3.55e−21 to about 4.26e−21 g cm⁻³ at step 34, dropped to about
2.56e−21 at step 39 and recovered to 2.88e−21 at step 42.
The gas temperature there was 143.77 K. The initial pressure and
velocity profiles are out of equilibrium. The transient requires
grid and timestep comparisons before interpreting the central motion.

The [independent energy reduction](step42/intervals.csv) between the
initial state and step 42 gives +4.91660e42 erg of cumulative imbalance,
0.12767% of the 3.85094e45 erg escaping in H₂ lines. Every step had
positive escaping energy, so this comparison uses the same denominator
as the explorer. The [individual differences](step42/increments.csv)
retain endpoint rounding separately. The cumulative discrepancy between
the recorded and independently reduced imbalance is 1.08e36 erg. These
comparisons check accounting with the same local EOS and recorded
fluxes. They cannot bound the physical error of those fluxes.

For a repeat, use the pinned source above with a 42-step budget, or
isolate the same prefix of the original run as follows. Use a new
directory and the saved checkpoint record. Check the digest before
analyzing. No active output is modified. Use the analysis checkout
at `257341d` or the identical reduction script in this report’s revision.

```sh
src="$D/z19-freefall-100"
copy="$D/prefix-step-42/z19-freefall-100"
mkdir -p "$copy/ck"
cp docs/verification/continuum/freefall/step42/latest.toml "$copy/"
cp "$src/config.toml" "$src/boundary.toml" "$copy/"
for i in $(seq 0 42); do cp "$src/ck/$(printf 'ck_%09d.h5' "$i")" "$copy/ck/"; done
for f in conservation solver; do head -43 "$src/$f.csv" > "$copy/$f.csv"; done
head -44 "$src/diagnostics.csv" > "$copy/diagnostics.csv"
julia --project=. --startup-file=no --compiled-modules=existing -O0 -t1 -e 'include("scripts/h2_interval.jl"); interval(ARGS[1],mkdir(ARGS[2]))' "$copy" "$D/prefix-step-42/check"
```

The restore routine checks the final checkpoint digest and both input
digests. A newly generated run must use its own record. The integrated
time of steps 2–42 was 461.2 wall seconds, excluding initialization,
the first step and output. Step 41 needed two Newton retries.

## Removing artificial pressure gradients from new initial states

[The core comparison](core.csv) isolates the density construction at
fixed mass, radius, velocity, composition and temperature. Use revision
`57ab773` for this experiment, before the H₂ arithmetic changed. The
old controls come from [the grid test](../grid/README.md). The transfer
verification requires exactly the same level populations when applied
to the old initial states.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. scripts/core_balance.jl "$T" "$D/core-balance" "$D/z19-bands-100" "$D/z19-bands-200"
```

Reconstructing the prescribed constant density by differencing enclosed
masses introduced a fractional spread up to 1.69e−15. Gravity tends to
zero at the center. Consequently spurious pressure accelerations of at
most 7.66e−15 and 2.12e−14 cm s⁻² could exceed local gravity by factors
of 220 and 403 on the 100- and 200-shell grids. Assigning the analytic
density directly in whole core shells gives zero pressure acceleration
on all 77 and 155 faces where temperature and composition are also
uniform. The interface masses are unchanged. The shell mass discrepancy
normalized by enclosed mass stays below 2.72e−16 and each initial H₂
luminosity is unchanged. The straddling shell retains its mass integral.
The velocity, halo and outer pressure gradients are still present.

This change applies to fresh starts. Both dynamical-time trials above
retain the earlier initialization. The initial comparison alone cannot
assign their later central motion to rounding.

## First elapsed free-fall time

At 86 accepted steps the 100-shell trial reached the specified
35,239,384,443,425.62 s. The [time history](first/diagnostics.csv)
shows an oscillating center. Its final density was 7.66734e−21 g cm⁻³,
2.158 times the initial density. Temperatures at the center ranged
from 107.1 to 179.2 K and ended at 174.70 K. The contiguous Mach 0.1
region contained 15.01 solar masses. The protostar criterion remained
false throughout. This calculation is a cloud experiment.

The [line stage checks](first/h2_stages.csv) give a largest discrepancy
of 1.53e−9 relative to the integrated absolute luminosity differences
and a largest local error of 5.28e−9 or less on the shell thermal scale.
The [recorded budget](first/conservation.csv) reports 2.33927e46 erg
escaping in H₂. Recomputing [the step increments](first/increments.csv)
from checkpoint states with higher precision in the extensive sums
gives a [cumulative imbalance](first/intervals.csv) of −1.56708e44 erg,
−0.670% on the line energy scale. This uses the original boundary work.
It includes any errors in that accounting.

The [solver history](first/solver.csv) records six Newton retries and
four error-test retries. The largest accepted curvature estimate was
1.026 at step 80, within the solver's 1.2 acceptance band. The estimate
targets one and does not bound the error in the central temperature.
One Julia thread spent 1,056.55 s in steps 2–86 including retries.
Step 1 with compilation took 302.44 s. Elapsed time from launch to
the final status was about 25.1 min. Peak RSS was 6.38 GB, much larger
than the 17.15 MB of stored files, including 87 checkpoints and the
source snapshot. The run made 293 transfer calls and reused the field
179 times including initialization and output.

The [hash list](first/z19-freefall-100.sha256) identifies the original
artifacts at the [saved endpoint](first/latest.toml). Check hashes in
the frozen directory. The original trial can advance independently.
To audit a repeat use the procedure above and then run

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/h2_interval.jl "$D/first-dynamical" "$D/z19-freefall-100"
```

### Comparing initial conditions

Both 100-shell trials match in physical time at step 26 (4,800.84 yr).
Their central temperatures differ by 2.04e−7 K. The integrated H₂
energies are 8.04109e43 and 8.01859e43 erg. The later central evolution
differs substantially. At 223,891 yr in the reference trial and
223,840 yr in the outer-spacing trial the temperatures were 139.89
and 79.03 K. Those two outputs are 51 yr apart. The next output of
the latter trial at 225,312 yr has a central temperature of 77.85 K.
These are neighboring samples, not a matched endpoint measurement.

The fixed outer gas reservoirs in these two runs also differ. At
22.55 pc, the same −0.401344 km/s velocity advects 1.35034e−4 and
1.25384e−4 solar masses per year, respectively. Each run used its
own last shell's mean density and midpoint temperature. Holding the
face inflow fixed across resolutions is necessary for a controlled
grid comparison. Neither trajectory establishes a converged collapse
time.

### Outer-spacing stop and background check

The outer-spacing run stopped during the second implicit stage of
step 56. Keep [the original artifacts](first/z19-freefall-outer.sha256).
The line solver rejected an input to the transfer before accepting
another step. Checkpoint 55 at 227,079.33 yr has central temperature
76.4800 K and density 1.39827e−21 g cm⁻³. The failure has no physical
endpoint interpretation.

The same [direct attenuation test](../sightlines/README.md) across all
87 and 56 frames verified 104,400 and 67,200 Float32 samples respectively.
The [group bounds](first/groups.csv) give a maximum [incident dipole
attenuation bound](first/depths.csv) below 2.92e−6 for these two early
trials. This test covers the radiative transport opacity. The separate
signed Planck absorption used for the H₂ continuum needs its own check.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/bath_depths.jl "$D/first-depths" "$D/z19-freefall-100" "$D/z19-freefall-outer"
```

The [stage input trace](../gain/README.md) identifies the coefficient that stopped the alternate grid and separates it from the last accepted state.

The [matched timestep comparison](time/README.md) shows a 15.7% change in central density even though the integrated line energies agree within 0.001%.

The [contraction interval through step 132](contraction/README.md) measures pressure support, central free-fall time and nonlinear retries.
