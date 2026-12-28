# H₂ transport through opaque cores

## What changed

The optimization in upstream commit 84fb7239 replaces transport in
deeply opaque cells with local emission and absorption. Its recursive
envelope solve also replaces the projected annuli of the excised core
with a single central disk at the default angular resolution. Opacity
suppresses transmitted intensity, but the angular weights, path lengths
and Doppler shifts in the *exterior* still depend on those annuli.

At Run 110 step 4916 the upstream change lowers the continuum absorption
in shell 119 by 15.93% and changes the net line power density in shell
121 by 1.79%. The escaping power changes by only 0.00206%. Restoring the
frequency grid alone leaves both local discrepancies. Restoring the
angular grid alone brings the shell 119 relative discrepancy down to
1.32e-11. See [quadrature controls](quad/work.csv) and the corresponding
compressed values.csv.gz. The frequency and angles flags mean that the
original full-grid sampling was retained in that dimension.

The experimental keyword `opaque_core=true` on `solve_h2_ali!` retains
both grids. It shortens each ray's interior path, evaluates the local
source function using the symmetric eight-point Gauss–Hermite rule
from 84fb7239 and shares the existing population iteration, energy
evaluation and convergence check. No second workspace is allocated.
The local approximation deposits net line power in the continuum and
sets the core's excess luminosity to zero. It applies only to a sphere
with spectral continuum data. The default still traces the entire grid.

Eligibility follows the upstream screen. Every line needs positive
continuum emission, continuum depth at least 2000 across the shell
and maximum possible line-centre opacity at most 1e-4 of the minimum
continuum opacity there. This ensures negligible radial transmission
and a weak perturbation to the continuum extinction. Two additional
qualifying zones are traced to isolate the interface. These conservative
choices are empirical. They do not guarantee accurate *local* cooling
when emission nearly cancels absorption. Moving boundaries, large
temperature gradients and weaker screens need separate tests.

## Run 110 results

The [single-thread sweep comparisons](summary.csv) use identical
checkpoints, tables, collision rates and ALI tolerance of 1e-12.
Sweep speedup uses the mean of two timed repetitions after warming
both methods, with the order reversed between pairs. For the revised
operator all four escaping powers and population arrays were unchanged.
The sampled net gas loss, continuum absorption and face luminosities
matched exactly outside the two shielding shells. The integrated
absolute gas-loss difference divided by the integral of absolute
reference gas loss was at most 4.14e-16. Local differences remain.
For example the largest absolute net change at step 4916 occurs in
shell 19 and is 1.03e-12 erg cm⁻³ s⁻¹.

| Step | Local shells | Sweep speedup | Full coupled step (s) | Local core coupled step (s) |
|---|---:|---:|---:|---:|
| [700](coupled/700/work.csv) | 56 | 1.17× | 75.55 | 67.07 |
| [1373](coupled/1373/work.csv) | 72 | 1.28× | 89.38 | 73.57 |
| [4916](coupled/4916/work.csv) | 117 | 2.60× | 78.01 | 50.74 |
| [5068](coupled/5068/work.csv) | 118 | 2.61× | 89.25 | 50.67 |

Each coupled comparison starts at the preceding checkpoint. The
archived f441d875 control must reproduce the accepted state exactly.
The full and local cases replace just the line solver in that archived
integrator. The reported coupled times use one full step and the mean
of two local trials including any in-call compilation. All use fresh
workspaces. The repeated local step reproduced the entire state.
Step durations, Newton iterations, GMRES iterations and transfer counts
matched. The maximum absolute differences from archive across shells
were 5.83e-11 K and 4.11e-15 in H₂ fraction. These are individual steps.
Longer continuous evolution, changes of the prefix during a step and
restart across the transition still need validation. No thermal closure
pass changes from 84fb7239 were applied in this experiment.

## Reproduction

From the repository root set B to the Run 110 directory, LIT to the
verified molecular tables, QT to the clean f441d875 project with its
manifest, and OUT to an empty absolute directory. Checkpoint hashes
are in timings.csv and coupled/*/calls.csv. Use a single worker.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
o=docs/verification/perf-integration/opaque
mkdir "$OUT/upstream"
git archive 84fb7239 src/kinetics | tar -x -C "$OUT/upstream"
for mode in check quad preserved; do
  src="$OUT/upstream"
  script=check
  if [ "$mode" = preserved ]; then src="$PWD"; fi
  if [ "$mode" = quad ]; then script=quadrature; fi
  julia --project=. --startup-file=no --compiled-modules=existing "$o/$script.jl" "$src" "$LIT" "$OUT/$mode" "$B" 4916 700 1373 5068
done
python3 -B "$o/compare_opaque.py" "$OUT"
julia --project="$QT" --startup-file=no --compiled-modules=existing "$o/coupled.jl" "$LIT" "$B" "$OUT/coupled" 4916 5068 1373 700
python3 -B "$o/test_opaque.py"
julia --project=. --startup-file=no --compiled-modules=existing test/test_h2_transfer.jl
```

The Python tests audit the committed tables. The report reads both
plain and gzip-compressed CSV. Timing and allocation samples depend
on machine load and compilation history.

## Coupled solver setting

For a new Eulerian calculation with verified coupled H₂ tables, set
`h2_opaque_core = true` in the TOML solver section or set
`options["solver"]["h2_opaque_core"] = true` before calling
`Titan.Config.config_from_dict(options)`. This experimental setting
uses the screen above for the initial ALI field and subsequent coupled
transfers. It participates in cache identity and checkpoint configuration.
False is omitted on serialization to preserve previous configuration
hashes. Existing runs retain full transport.

The [30-step radiation pulse](pulse/README.md) tests the approximation
on an evolving state. Repeat in each new regime before relying on it.
