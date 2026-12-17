# Infrared timestep sensitivity in two 101-shell clouds

The [coupled hot-core comparison](hot/README.md) repeats the Run 93
retry with the original HD rate and tests both IR representations.
The updated solver avoids the retry. Flux differences between
representations remain appreciable at four substeps.

[Time refinement](check/cost.csv) · [Profile differences](check/profiles.csv) · [Angular balance](check/angles.csv) · [Cold gas](check/cloud/fixed.csv) · [Hot core](check/hot/fixed.csv) · [Trial data](clock.tar.xz)

The transient transport solver keeps an inward and outward mean on
every ray segment. A time independent source and extinction generally
produce a spatially varying intensity. Treating the saved means as
piecewise constant reintroduces gradients each time a step begins.
The [one-segment reconstruction](../README.md) fits the previous
profile to the mean using the current source and opacity. This keeps a
stationary ray stationary, using the same stored state. It can still
misrepresent a moving front.

## Independent test with material held fixed

The first state is the [short-clock experiment](../../../z19-wide/three-body/hd-cycle/join/intersection/results/after/README.md)
near 2,000 K, checkpoint 499. This is an artificial replay following a
sequence of short steps to a prescribed time. The second is Run 94 at
checkpoint 410, just before an [IR-limited hot step](../../../lw-predictor/control/README.md).
Use 85.63389277059817 s and 72.28713774234124 s respectively.
In Run 94 shells 31 and 32 have widths of 28.5 and 36.8 light seconds.

Hold the material coefficients, scattering source, work and incident
CMB fixed. Remove feedback and moment matching for this test only.
Start either from the steady field computed by independent formal
integration or the saved directional means. Integrate along each
characteristic from its foot at the initial time to the face, following
each turning ray. Keep the same annular geometry as Titan. The Python
implementation integrates the shell volumes separately and gives
identical rounded references at 64 and 80 decimal digits. Compare each
representation with its own initial profile. A stored mean alone
cannot distinguish between them.

Flux errors are maxima over faces with nonzero angular weight, divided
by the reference peak on that set. This includes faces blending with
the thick moment equation. The CSV files also give all-face errors.
The origin has zero flux. Face numbers here start at one for the first
positive radius.

| Initial state | Constant, one step | Reconstructed, one step | Constant, 32 steps | Reconstructed, 32 steps |
|---|---:|---:|---:|---:|
| Cloud steady | 3.14% | < 10⁻¹⁴ | 4.66% | < 10⁻¹⁴ |
| Cloud checkpoint | 3.50% | 0.334% | 4.85% | 0.381% |
| Hot steady | 4.70% | < 10⁻¹⁴ | 10.96% | < 10⁻¹⁴ |
| Hot checkpoint | 8.37% | 1.77% | 11.05% | 1.94% |

The steady control isolates a numerical source of variability. The
finite-time checkpoint error still increases between one and 32 steps
on this angular grid. See [path refinement](../paths/README.md) for
why a small timestep alone is insufficient.

## Coupled cloud from 499

Repeat with all six groups, evolving gas, chemistry, H₂ line transfer,
convection, matched rays and the original tolerances. The unrestricted
265.8103449469945 s proposal reproduces the original state at 500
exactly. Starting from that same 499 state with reconstruction changes
the accepted timestep. The two accepted endpoints have different times.

| Method | Accepted s | Time rejections | GMRES | H₂ transfers | Warm solver s | Allocated MB |
|---|---:|---:|---:|---:|---:|---:|
| Constant | 85.634 | 3 | 39 | 16 | 35.82 | 383.5 |
| Reconstructed | 186.067 | 1 | 20 | 8 | 17.94 | 199.4 |

This single proposal advances 2.17 times as far. It is too short to
predict sustained speedup. Peak process RSS including compilation was
3.18 and 3.23 GB. The allocation column measures cumulative allocation
during the proposal. Neither method adds checkpoint arrays.

Now prescribe identical endpoints using the original accepted duration.
At the first endpoint the normalized error decreases from 1.1444 to
0.2545. The table shows maximum absolute endpoint differences divided
by the coarser peak. All comparisons include both parts of the clock.
The constant method takes three steps for the two requested intervals,
splitting the second interval in half to obey its own controller.

| Requested subdivisions | Constant IR energy | Reconstructed IR energy | Constant IR flux | Reconstructed IR flux |
|---|---:|---:|---:|---:|
| 1 to 2 | 0.542% | 0.00698% | 1.278% | 0.0375% |
| 2 to 4 | 0.408% | 0.00875% | 0.140% | 0.0175% |
| 4 to 8 | 0.601% | 0.00876% | 0.274% | 0.00846% |

At eight steps the methods differ by up to 1.93% of peak IR energy,
4.58% of peak IR flux, 1.21 × 10⁻⁷ K and 1.08 × 10⁻¹² in H₂ fraction.
At every accepted endpoint the angular integral agrees with scalar
IR energy to 6.42 × 10⁻¹² relative or better. All saved directional
means including the bath are nonnegative. The sum of absolute step
energy imbalances relative to escaping H₂ energy varies from 0.024%
to 0.120% in the matched comparisons. It does not converge monotonically.
The reconstructed flux is much less sensitive to step length. The
energy differences have yet to show convergence, and this coupled
test does not address the later hot stages. Keep the change opt-in.

## Reproduce the measurements

Use the verification checkout with Python 3.11+, HDF5 tools and xz.
The archives contain experimental data, separate from continuous
runs. Preserve directory names when extracting the comparisons.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/cloud-envelope/transport/reconstruct
base=docs/verification/z19-wide/three-body/hd-cycle/join/intersection
cloud="$base/results/after/check"
lw=docs/verification/lw-predictor/control
work=$(mktemp -d)
(cd "$lw" && shasum -a 256 -c inputs.sha256)
(cd "$p" && shasum -a 256 -c archive.sha256)
tar -xJf "$lw/inputs.tar.xz" -C "$work"
tar -xJf "$p/clock.tar.xz" -C "$work"
tar -xJf "$p/installed.tar.xz" -C "$work"
hot="$work/lw-limits/r94"
python3 -B -m unittest test_ir_schedule
python3 -B test/check_ir_installed.py "$work"
python3 -B test/check_ir_clock.py "$cloud" "$hot" "$work" "$work/check"
diff -r "$p/check" "$work/check"
```

For new calculations set LIT to the verified H₂ and CIA tables. Use
Julia 1.12.6 projects J at `5cca66b4375fc5eb9ce5d0da346754240602c9fc`
and X at `6607545c565d626c57a2536a90d3b4e5048c1388`. The original
X checkout supplies the solver for both coupled cases. Only the shape
case replaces the sweep inside the replay process. Its saved
configuration omits this override. Keep its directory label.
Timings and memory will differ.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
(cd "$base" && shasum -a 256 -c steps.sha256)
tar -xJf "$base/steps.tar.xz" -C "$work"
fresh=$(mktemp -d)
jl=(julia --startup-file=no --compiled-modules=existing -t1)
for method in constant shape; do
    "${jl[@]}" --project="$X" test/ir_at_clock.jl "$LIT" "$work/steps" "$cloud" "$fresh/$method" "$method"
done
"${jl[@]}" --project="$X" -O1 test/ir_clock_frozen.jl "$LIT" "$work/steps" "$cloud/trial-499.h5" "$cloud/trial-500.h5" "$fresh/cloud"
"${jl[@]}" --project="$J" -O1 test/ir_clock_frozen.jl "$LIT" "$hot" "$hot/ck/ck_000000410.h5" "$hot/ck/ck_000000411.h5" "$fresh/hot"
python3 -B test/check_ir_clock.py "$cloud" "$hot" "$fresh" "$fresh/check"
```

### Integrated solver check

The [test summaries](tests.txt) cover the smoke, workflow, solver and
production gates plus the matched IR, transient IR and time-dependent
ray tests. All passed. The solver and production gates are regression
checks on the default configuration. The dedicated tests exercise both
history methods, including a fresh workspace after checkpoint reload.

Use the solver checkout at `38fccc25dcdc53e7c8a3b9dd99b9bcdfe6c7d646`
as IP. The integration test changes only the radiation configuration
for a new offline trial starting at 499. It requires exact state and
ledger equality with the process-local trials. Only the integrated
version records the reconstruction in the saved configuration.
The solver and reproduction scripts must use precompiled images.
Run `julia --startup-file=no -t1 --project="$IP" -e 'using Titan'`
once if this checkout has no image. Use the same preparation for X
and J before generating new prototype data.

Both methods matched their respective uncapped prototypes exactly
with the package image loaded, including the full state and the
radiation and step ledgers. A managed 12-shell test advanced two
steps, resumed for a third step at 9,500,000 s, and retained all
three IR settings through checkpoint reload. The prototype test
starts at a prescribed state. Only the small launcher test starts
from fresh cloud data here.

The [integration archive](installed.tar.xz) also preserves a failed
first comparison. The first run used `--compiled-modules=existing`
while the new package image was unavailable. It reproduced the
constant method's step CSV and every saved field except 32 group 3
fluxes. The maximum difference was 6.51 × 10⁻³⁰ erg cm⁻² s⁻¹,
5.02 × 10⁻¹⁹ of peak LW flux or less. The unscaled radiation
ledger also differed in low bits. This trial stopped before the
second method. The exact check remains in place. The different
compilation paths are associated with this difference. Its first
arithmetic origin was not isolated.

Building the 563 MiB package image took about 15 minutes on one
core, with the compiler process observed above 19 GB RSS. Compilation
accounted for 370.35 s of the initial 405.81 s step timer without the
image. With the image those times were 60.30 s of 96.28 s. The
steady running cost is much smaller. Managed simulation timings
during these tests may include time paused for the four-core limit.

```bash
"${jl[@]}" --project="$IP" test/ir_clock_integrated.jl "$LIT" "$work/steps" "$cloud" "$work" "$fresh/integrated"
(
    cd "$IP"
    export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
    for gate in smoke workflow solver production; do bin/titan test "$gate"; done
    "${jl[@]}" --project=. -O1 -e 'include("test/test_matched_ir.jl"); include("test/test_transient_ir.jl"); include("test/test_cloud_time_rays.jl")'
    bin/titan run eulerian --out "$fresh/cli" --nz 12 --steps 2 --every 1 --snap 1 --matched-ir --reconstruct-ir
    bin/titan resume "$fresh/cli" --steps 1 --every 1 --snap 1
    bin/titan status "$fresh/cli"
)
```
