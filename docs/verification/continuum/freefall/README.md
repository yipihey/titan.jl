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
