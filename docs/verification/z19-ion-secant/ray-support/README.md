# Keeping every contributing H₂ frequency on each ray

The original solver (`7dafa1ed`) spends 5,916 of 10,179 [sampled
stacks](samples.csv) in H₂ transfer over steps 386–388 of Run 63.
The counts for Jacobian products (2,333) and the zone convection
response (912) are also inclusive. Do not add nested counts. This
is one short, retry-heavy interval. The [sampled comparison](sampled-check.csv)
includes profiling overhead on the control alone.

## Which work can be removed?

The incident intensity of the line *excess* is zero. A frequency
outside every shifted profile on the whole ray, inward and outward,
keeps zero excess through the continuum. It cannot affect a local
line moment or the escaping excess. A bin outside just the **current
shell's** profile can carry a signal from an earlier crossing and
must still propagate through the continuum.

Candidate `1515ce5e` takes one enclosing interval per ray, including
any gaps. It tests the existing strict six-width profile boundary in
the original order of operations to avoid rounding shifts near the
cutoff. The cutoff itself, all 100 rays, all 231 transitions,
quadrature weights, continua and tolerance remain unchanged. This
checks equivalence to the existing discretization. The physical
accuracy of that discretization requires separate convergence tests.

## Paired full transfers

From each checkpoint, warm both solvers and alternate which runs
first in four [pairs](timings.csv). Times are medians in seconds,
including statistical equilibrium and the diagnostic sweep. The
omitted fraction counts [velocity samples](support.csv) per transition
across the two legs weighted by the number of shells crossed.

| Step | Velocity bins | Omitted | Original | Candidate | Time saved |
|---:|---:|---:|---:|---:|---:|
| 0 | 69 | 14.50% | 0.9416 | 0.9017 | 4.24% |
| 190 | 63 | 6.37% | 1.4439 | 1.4272 | 1.16% |
| 266 | 109 | 26.84% | 2.1586 | 2.1197 | 1.80% |
| 323 | 397 | 65.13% | 3.0423 | 2.5104 | 17.48% |
| 388 | 445 | 64.95% | 3.2675 | 2.6406 | 19.19% |
| 399 | 451 | 64.42% | 3.2938 | 2.6728 | 18.85% |

The independent support audit at `d34cac48` enumerates both signs
in every shell on each ray. It found zero missing samples with
nonzero profile. Every pair matched all nine [output arrays](fields.csv)
bit for bit, ALI statistics exactly and total allocated bytes exactly.
The populations also reproduce the archived values. The small
differences at early times could be affected by machine load.

## Coupled replays

Start at 384 and use step 385 for warmup. Compare the [control](control.csv)
and [trial](trial.csv) without profiling. Both include two error
retries, 27 transfers and 420 GMRES iterations in the three timed
steps. They advance 69,084.307 s. The [comparison](check.csv) checks
all four HDF5 checkpoints with no tolerance. Each also matched the
archived run. Measured time falls from 152.20 to 142.25 s (6.54%)
with the same 1,810,428,704 bytes cumulatively allocated. This is
a single timing pair. It cannot predict the savings for an entire run.

Peak process memory includes compilation. The candidate peaks at
6.31 GB while the measured state, Newton and line workspaces together
occupy about 23 MB. This change saves work on the existing buffers.
Memory use during compilation and the high allocation volume per step
remain separate problems.

## Additional regression checks on the candidate

After the [mass flux change](../newton/secant/surface/accretion/README.md)
in `9f4d8dab`, [smoke](gates/smoke.txt), [workflow](gates/workflow.txt)
and [solver](gates/solver.txt) tests passed. The last covered 12,613
checks. Both logarithmic and sinh grids passed exact continuation.

The [original production gate](gates/production.txt) passed 395 of
399 assertions. The four D1 discrepancies also appear in the
[previous assessment](../../production-slopes/README.md). In the
two-step initial cloud test the first radiation energy derivative
has relative error 1.58 × 10⁻⁶ and group 4 flux 1.10 × 10⁻⁴.
In the front test two rows qualify for the cancellation check
where the fixture expects four or five. The convection-off
temperature derivative has best discrepancy 6.51 × 10⁻⁹ against
2 × 10⁻⁹. This suite uses analytic H₂ cooling in the cloud test.
It does not exercise the ray optimization there. The restart,
convection and order gates all passed. Keep the candidate
experimental.

For the original gate logs, run the following from `9f4d8dab`
with the same Julia launcher options as below. Set the library
and Julia threads to one. The last command exits unsuccessfully.
Log paths are abbreviated.

```bash
export TITAN_GATES_SCRATCH="$OUT/gates"
mkdir "$TITAN_GATES_SCRATCH"
bin/titan test smoke
bin/titan test workflow
bin/titan test solver
bin/titan test production
```

### Independent derivative checks

The [additional tests](../../production-slopes/README.md) from
`cdef0fca` passed [518 of 518 checks](gates/tangents.txt) against
`9f4d8dab` in 9m25.7s. They test derivatives on the selected limiter
branch and separate cancellation and finite-difference truncation
errors. After removing timing fields and the solver label, the
entire log matches the [Run 63 results](../tangents.txt). Both
solvers exhibit the same four failures on the original tests.

Use the candidate checkout for the working directory and Julia
project, with TAN pointing to the independent test checkout.
Set p to the absolute directory containing this report.

```bash
export TITAN_GATES_SCRATCH="$OUT/ray9-tangents"
mkdir "$TITAN_GATES_SCRATCH"
unset TITAN_GATES_ONLY
test "$(git -C "$TAN" rev-parse HEAD)" = cdef0fcac9591e0cc6558d5ec7654ac170cd3d06
(cd "$R" && julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$R" \
  -e 'using Titan, LinearAlgebra
      @assert pkgdir(Titan)==pwd() && Threads.nthreads()==BLAS.get_num_threads()==1
      include(ARGS[1])' "$TAN/test/test_production_gates.jl") > "$TITAN_GATES_SCRATCH/check.log" 2>&1
normalized_log() {
  sed -E '/^Testing solver /d;s/  \([0-9.]+ s\)$//;s/  [0-9]+m[0-9.]+s$//' "$1"
}
normalized_log "$TITAN_GATES_SCRATCH/check.log" | cmp - <(normalized_log "$p/../tangents.txt")
```

## Reproduction

Use the [Run 63 setup](../README.md), a fresh OUT, original S at
`7dafa1ed` and candidate R at `d34cac48`. Run from the verification
checkout. Neither replay writes to the live solver or archive.
The [checkpoint manifest](../newton/secant/molecular/later/prefix.sha256)
pins inputs. Warmup includes Julia compilation. The wall times and
peak process memory depend on the machine and concurrent load.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1)
p=docs/verification/z19-ion-secant/ray-support
d="$OUT/through399"
python3 -B scripts/cloud_prefix.py "$Y" 399 "$d" --extend
pin="$d/prefix.sha256"
cmp "$pin" "$p/../newton/secant/molecular/later/prefix.sha256"
"${j[@]}" --project="$R" "$R/test/test_h2_transfer.jl"
"${j[@]}" --project="$R" "$R/scripts/compare_h2_sweeps.jl" "$S" "$TABLES" "$OUT/pairs" 4 "$Y" 0 "$Y" 190 "$Y" 266 "$Y" 323 "$Y" 388 "$Y" 399
cmp "$p/support.csv" "$OUT/pairs/support.csv"
cmp "$p/fields.csv" "$OUT/pairs/fields.csv"
for label in profile trial control
do
  project="$S"
  opts=()
  if [ "$label" = trial ]; then project="$R"; fi
  if [ "$label" != profile ]; then opts=(--trial); fi
  "${j[@]}" --project="$project" scripts/profile_cloud_steps.jl "$TABLES" "$Y" "$pin" "$OUT/$label" 385 388 2.840184e14 "${opts[@]}"
done
python3 -B scripts/compare_cloud_cost.py "$OUT/profile" "$OUT/trial" --archive "$Y" "$pin"
python3 -B scripts/compare_cloud_cost.py "$OUT/control" "$OUT/trial"
python3 -B -m unittest discover -s test -p test_cloud_cost.py
```
